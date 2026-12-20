# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aymane Faham
"""Read Workflow 01 outputs and prepare VarVAMP assays for validation."""

from __future__ import annotations

import csv
import json
import math
import re
from pathlib import Path

from . import run_management as _run_management
from .fasta import IUPAC_DNA, read_fasta, write_fasta
from .questions import ask_yes_no
from .run_management import compact_path, progress, sanitize_identifier, section


def _legacy_project_relative_candidate(path: Path) -> Path | None:
    """Recover a repository-relative suffix from an older absolute path."""
    for marker in ("results", "work", "data"):
        if marker in path.parts:
            return Path(*path.parts[path.parts.index(marker):])
    return None


def resolve_manifest_path(value: str | Path, manifest_path: Path) -> Path:
    """Resolve current and legacy manifest paths without changing their meaning."""
    repository_root = Path.cwd().resolve()
    path = Path(value).expanduser()

    if path.is_absolute():
        resolved = path.resolve()
        if resolved.exists():
            return resolved
        legacy_relative = _legacy_project_relative_candidate(resolved)
        if legacy_relative is not None:
            remapped = (repository_root / legacy_relative).resolve()
            if remapped.exists():
                return remapped
        return resolved

    repository_candidate = (repository_root / path).resolve()
    if repository_candidate.exists():
        return repository_candidate

    manifest_candidate = (manifest_path.parent / path).resolve()
    if manifest_candidate.exists():
        return manifest_candidate
    return repository_candidate


def load_design_manifest(manifest_path: Path) -> dict[str, object]:
    """Load and validate the Workflow 01 design-to-validation handoff."""
    manifest_path = manifest_path.expanduser().resolve()
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Design manifest not found: {manifest_path}")

    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as error:
        raise ValueError(f"Invalid JSON in design manifest {manifest_path}: {error}") from error

    if not isinstance(manifest, dict):
        raise ValueError(f"Design manifest must be a JSON object: {manifest_path}")
    if manifest.get("workflow_stage") not in (None, "design"):
        raise ValueError(f"Manifest is not an assay-design manifest: {manifest_path}")
    project_name = manifest.get("project_name")
    if not isinstance(project_name, str) or not project_name.strip():
        raise ValueError("Design manifest does not contain a valid project_name.")
    varvamp = manifest.get("varvamp")
    if not isinstance(varvamp, dict):
        raise ValueError("Design manifest does not contain a VarVAMP section.")
    mode = str(varvamp.get("mode") or "").lower()
    if mode not in {"single", "qpcr", "tiled"}:
        raise ValueError("Design manifest does not identify a completed SINGLE/QPCR/TILED run.")

    result_value = varvamp.get("result_dir")
    if not result_value:
        directories = manifest.get("result_directories")
        if isinstance(directories, dict):
            result_value = directories.get("varvamp")
    if not result_value:
        raise ValueError("Design manifest does not contain a VarVAMP result directory.")
    result_dir = resolve_manifest_path(str(result_value), manifest_path)
    if not result_dir.is_dir():
        raise FileNotFoundError(
            "VarVAMP result directory referenced by the design manifest does not "
            f"exist: {result_dir}"
        )
    manifest["_manifest_path"] = str(manifest_path)
    manifest["_resolved_varvamp_result_dir"] = str(result_dir)
    manifest["_resolved_mode"] = mode
    return manifest


def find_design_manifests() -> list[Path]:
    """Find run-level Workflow 01 manifests, newest first."""
    root = Path.cwd() / "results"
    if not root.is_dir():
        return []
    candidates = (
        path.resolve()
        for path in root.glob("*/design/*/assay_design_manifest.json")
        if path.is_file()
    )
    return sorted(set(candidates), key=lambda path: path.stat().st_mtime, reverse=True)


def choose_design_run(
    requested_manifest: Path | None,
) -> tuple[str, Path, Path, dict[str, object], str, str]:
    """Select a completed design run and return its mode and provenance."""
    paths = (
        [requested_manifest.expanduser().resolve()]
        if requested_manifest is not None
        else find_design_manifests()
    )
    if not paths:
        raise FileNotFoundError(
            "No assay_design_manifest.json was found under "
            "results/<project>/design/<run_id>/. Run Workflow 01 first or "
            "provide --design-manifest."
        )

    valid: list[tuple[Path, dict[str, object]]] = []
    errors: list[str] = []
    for path in paths:
        try:
            valid.append((path, load_design_manifest(path)))
        except (FileNotFoundError, ValueError) as error:
            errors.append(f"{path}: {error}")
    if not valid:
        raise RuntimeError(
            "No usable Workflow 01 design manifest was found.\n" + "\n".join(errors)
        )

    print("\n1. Assay-design run")
    print("===================")
    if requested_manifest is None:
        for idx, (path, manifest) in enumerate(valid, start=1):
            mode = str(manifest["_resolved_mode"]).upper()
            project = str(manifest["project_name"])
            design_run = str(manifest.get("run_id") or path.parent.name)
            design_input = Path(str(manifest.get("input_fasta", "unknown"))).name
            print(
                f"{idx}. {project} | {mode} | design run {design_run} | "
                f"input {design_input}"
            )
        while True:
            raw = input("Select the assay-design run by number: ").strip()
            try:
                selected = int(raw)
            except ValueError:
                print("Please enter one of the displayed numbers.")
                continue
            if 1 <= selected <= len(valid):
                manifest_path, manifest = valid[selected - 1]
                break
            print("Selection outside the available range.")
    else:
        manifest_path, manifest = valid[0]

    mode = str(manifest["_resolved_mode"])
    result_dir = Path(str(manifest["_resolved_varvamp_result_dir"]))
    project_name = sanitize_identifier(str(manifest["project_name"]), "Project name")
    design_run_id = sanitize_identifier(
        str(manifest.get("run_id") or manifest_path.parent.name), "Design run ID"
    )
    print(f"Project     : {project_name}")
    print(f"Design run  : {design_run_id}")
    print(f"Mode        : {mode.upper()}")
    print(f"VarVAMP dir : {compact_path(result_dir)}")
    print(f"Manifest    : {compact_path(manifest_path)}")
    if requested_manifest is None and not ask_yes_no("Use this design run?"):
        raise RuntimeError("Assay-design run selection cancelled.")
    return mode, result_dir, manifest_path, manifest, project_name, design_run_id


def find_varvamp_result_directories() -> list[tuple[str, Path]]:
    """Compatibility helper backed by Workflow 01 manifests."""
    found: list[tuple[str, Path]] = []
    for manifest_path in find_design_manifests():
        try:
            manifest = load_design_manifest(manifest_path)
        except (FileNotFoundError, ValueError):
            continue
        found.append(
            (
                str(manifest["_resolved_mode"]),
                Path(str(manifest["_resolved_varvamp_result_dir"])),
            )
        )
    return found


def choose_varvamp_result() -> tuple[str, Path]:
    """Compatibility wrapper; new code should use choose_design_run()."""
    mode, result_dir, _, _, _, _ = choose_design_run(None)
    return mode, result_dir


def _pick_column(fieldnames: list[str], tokens: tuple[str, ...]) -> str | None:
    lowered = {name: name.strip().lower() for name in fieldnames}
    for token in tokens:
        for name, lower in lowered.items():
            if lower == token:
                return name
    for token in tokens:
        for name, lower in lowered.items():
            if token in lower:
                return name
    return None


def _resolve_varvamp_file(result_dir: Path, *filenames: str) -> Path:
    """Find a native VarVAMP output; reject ambiguous conflicting duplicates."""
    found = [result_dir / name for name in filenames if (result_dir / name).is_file()]
    if not found:
        raise FileNotFoundError(
            f"VarVAMP output not found in {result_dir}. "
            f"Expected one of: {', '.join(filenames)}."
        )
    if len(found) > 1:
        first = found[0].read_bytes()
        if any(path.read_bytes() != first for path in found[1:]):
            raise RuntimeError(
                "Conflicting VarVAMP output files: "
                + ", ".join(str(path) for path in found)
            )
    return found[0]


def parse_varvamp_header(header: str) -> tuple[str, str]:
    """Return the original assay ID and the LEFT/PROBE/RIGHT oligo role."""
    match = re.fullmatch(r"(.+)_(LEFT|PROBE|RIGHT)", header, flags=re.IGNORECASE)
    if not match:
        raise ValueError(
            f"Unrecognized VarVAMP header: {header!r}. "
            "Expected _LEFT, _PROBE or _RIGHT."
        )
    return match.group(1), match.group(2).upper()


def read_varvamp_primer_table(primer_tsv: Path) -> dict[str, str]:
    """Read primer ID -> degenerate oligonucleotide sequence from primers.tsv."""
    if not primer_tsv.is_file():
        raise FileNotFoundError(f"VarVAMP primer table not found: {primer_tsv}")
    with primer_tsv.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = list(reader.fieldnames or [])
        if not columns:
            raise RuntimeError(f"No header was found in {primer_tsv.name}.")
        id_col = _pick_column(columns, ("primer_name", "primer", "name", "id"))
        seq_col = _pick_column(
            columns, ("seq", "sequence", "ambiguous_sequence", "primer_sequence")
        )
        if seq_col is None:
            raise RuntimeError(
                f"Could not identify the primer-sequence column in {primer_tsv.name}. "
                f"Columns found: {', '.join(columns)}"
            )
        rows = list(reader)

    primers: dict[str, str] = {}
    for index, row in enumerate(rows, start=1):
        seq = str(row.get(seq_col) or "").strip().upper()
        if not seq or not set(seq) <= IUPAC_DNA:
            continue
        primer_id = str(row.get(id_col) or "").strip() if id_col else ""
        if not primer_id:
            primer_id = f"primer_{index}"
        if primer_id in primers:
            raise ValueError(f"Duplicate VarVAMP primer identifier: {primer_id}")
        primers[primer_id] = seq
    if not primers:
        raise RuntimeError(f"No usable primer sequences were parsed from {primer_tsv}.")
    return primers


def read_varvamp_assignments(
    assignment_file: Path,
    primer_ids: set[str],
) -> list[tuple[str, str, str]]:
    """Read assay-to-primer assignments while keeping varVAMP_N identifiers."""
    if not assignment_file.is_file():
        raise FileNotFoundError(
            "VarVAMP primer-to-amplicon assignment file not found: "
            f"{assignment_file}"
        )

    pairs: list[tuple[str, str, str]] = []
    seen_pairs: set[tuple[str, str]] = set()
    seen_names: set[str] = set()
    with assignment_file.open("r", encoding="utf-8-sig", errors="replace") as handle:
        for line_number, raw in enumerate(handle, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue

            # Native varVAMP output has exactly two primer IDs per line.
            fields = [field.strip() for field in line.split("\t")]
            if len(fields) >= 2 and fields[0] in primer_ids and fields[1] in primer_ids:
                left_id, right_id = fields[:2]
            else:
                # Compatibility with older/tabular formats containing other columns.
                matched = [
                    primer_id for primer_id in primer_ids
                    if re.search(
                        rf"(?<![A-Za-z0-9_.-]){re.escape(primer_id)}(?![A-Za-z0-9_.-])",
                        line,
                    )
                ]
                matched.sort(key=line.find)
                if len(matched) != 2:
                    if line_number == 1 and "primer" in line.lower():
                        continue
                    raise ValueError(
                        f"Expected exactly two known primers in {assignment_file.name} "
                        f"line {line_number}: {line!r}"
                    )
                left_id, right_id = matched

            name_left, role_left = parse_varvamp_header(left_id)
            name_right, role_right = parse_varvamp_header(right_id)
            if name_left != name_right or (role_left, role_right) != ("LEFT", "RIGHT"):
                raise ValueError(
                    f"Invalid LEFT/RIGHT assignment in {assignment_file.name}, "
                    f"line {line_number}: {left_id} / {right_id}"
                )
            if (left_id, right_id) in seen_pairs:
                continue
            if name_left in seen_names:
                raise ValueError(f"Duplicate VarVAMP amplicon identifier: {name_left}")
            seen_pairs.add((left_id, right_id))
            seen_names.add(name_left)
            pairs.append((name_left, left_id, right_id))

    if not pairs:
        raise RuntimeError(
            f"No primer pairs could be recovered from {assignment_file.name}."
        )
    return pairs


def load_varvamp_assay_metadata(
    result_dir: Path,
) -> dict[str, dict[str, int | float | str | None]]:
    """Read SINGLE/TILED size, Tm, pool and reference positions from VarVAMP.

    Coordinates in primers.tsv are 1-based inclusive. The returned metadata
    is intentionally separate from the LEFT/RIGHT primer sequences, so it
    cannot change the established scheme API used by Workflow 02.
    """
    primer_file = _resolve_varvamp_file(result_dir, "primers.tsv", "primer.tsv")
    assignment_file = _resolve_varvamp_file(
        result_dir,
        "primer_to_amplicon_assignment.tabular",
        "primer_to_amplicon_assignments.tabular",
    )
    primer_ids = set(read_varvamp_primer_table(primer_file))
    pairs = read_varvamp_assignments(assignment_file, primer_ids)
    with primer_file.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        by_primer = {str(row.get("primer_name") or "").strip(): row for row in reader}

    metadata: dict[str, dict[str, int | float | str | None]] = {}
    for scheme, left_id, right_id in pairs:
        left, right = by_primer[left_id], by_primer[right_id]

        def required_int(field: str) -> int:
            a, b = int(left[field]), int(right[field])
            if a != b:
                raise ValueError(f"Inconsistent {field} for {scheme}: {a} != {b}")
            return a

        def optional_float(row: dict[str, str], field: str) -> float | None:
            value = str(row.get(field) or "").strip()
            return float(value) if value else None

        length = required_int("amplicon_length")
        if length <= 0:
            raise ValueError(f"Invalid VarVAMP amplicon length for {scheme}: {length}")
        pool = str(left.get("pool") or "").strip()
        if pool != str(right.get("pool") or "").strip():
            raise ValueError(f"Inconsistent pool assignment for {scheme}")

        l_start, r_stop = int(left["start"]), int(right["stop"])
        if l_start < 1 or r_stop < l_start:
            raise ValueError(f"Invalid VarVAMP reference positions for {scheme}")
        if r_stop - l_start + 1 != length:
            raise ValueError(f"Amplicon coordinates/length disagree for {scheme}")

        metadata[scheme] = {
            "amplicon_length": length,
            "pool": pool,
            "reference_start": l_start,
            "reference_end": r_stop,
            "forward_mean_tm": optional_float(left, "mean_temp"),
            "reverse_mean_tm": optional_float(right, "mean_temp"),
        }
    return metadata



def _load_qpcr_amplicon_sizes(
    result_dir: Path,
    schemes: dict[str, dict[str, str]],
) -> dict[str, tuple[int, str]]:
    """Recover true qPCR design lengths, never guess from primer lengths.

    varVAMP provides qPCR amplicon properties in qpcr_design.tsv and a BED
    file of design spans. Use explicit length fields preferentially; BED
    intervals are zero-based half-open, so length=end-start.
    """
    sizes: dict[str, tuple[int, str]] = {}
    design_file = result_dir / "qpcr_design.tsv"
    if design_file.is_file():
        with design_file.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            cols = reader.fieldnames or []
            id_col = _pick_column(
                cols, ("amplicon_name", "scheme_name", "scheme", "amplicon_id", "name", "id")
            )
            len_col = _pick_column(
                cols, ("amplicon_length", "amplicon_size", "length_bp", "size_bp", "length", "size")
            )
            for row in reader:
                if not id_col or not len_col:
                    continue
                name = str(row.get(id_col) or "").strip()
                # Some varVAMP tables refer to the same assay as varVAMP_1_AMP.
                candidate = name if name in schemes else re.sub(
                    r"(?:_amplicon|_amp)$", "", name, flags=re.IGNORECASE
                )
                if candidate not in schemes:
                    continue
                raw = str(row.get(len_col) or "").strip()
                if not raw:
                    continue
                try:
                    length = int(raw)
                except ValueError as error:
                    raise ValueError(
                        f"Invalid qPCR amplicon length for {candidate}: {raw!r}."
                    ) from error
                if not 1 <= length <= 100000:
                    raise ValueError(f"Invalid qPCR amplicon length for {candidate}: {length}.")
                if candidate in sizes and sizes[candidate][0] != length:
                    raise ValueError(f"Conflicting qPCR amplicon lengths for {candidate}.")
                sizes[candidate] = (length, "qpcr_design.tsv")

    bed_file = result_dir / "amplicons.bed"
    if bed_file.is_file():
        with bed_file.open("r", encoding="utf-8") as handle:
            for line_number, line in enumerate(handle, 1):
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 4:
                    continue
                identifier = fields[3].strip()
                scheme = identifier if identifier in schemes else re.sub(
                    r"(?:_amplicon|_amp)$", "", identifier, flags=re.IGNORECASE
                )
                if scheme not in schemes:
                    continue
                try:
                    start, stop = int(fields[1]), int(fields[2])
                except ValueError as error:
                    raise ValueError(
                        f"Invalid BED coordinates for {scheme} at {bed_file}:{line_number}."
                    ) from error
                if start < 0 or stop <= start:
                    raise ValueError(f"Invalid BED amplicon interval for {scheme}.")
                length = stop - start
                if scheme in sizes and sizes[scheme][0] != length:
                    raise ValueError(
                        f"qpcr_design.tsv and amplicons.bed disagree for {scheme}: "
                        f"{sizes[scheme][0]} != {length}."
                    )
                sizes.setdefault(scheme, (length, "amplicons.bed"))
    return sizes


def load_varvamp_qpcr_tm_metadata(
    result_dir: Path,
    schemes: dict[str, dict[str, str]],
) -> dict[str, dict[str, int | float | str | None]]:
    """Read real varVAMP QPCR primer Tms and designed amplicon lengths.

    Native ``qpcr_primers.tsv`` uses independent ``qpcr_scheme`` and
    ``oligo_type`` columns, not a ``primer_name`` column. Also accept older
    tables with identifiers such as ``varVAMP_0_LEFT`` in one column.
    Only LEFT and RIGHT contribute to the MFEprimer -t threshold; a PROBE
    row must never change the primer-pair temperature threshold.
    """
    table = _resolve_varvamp_file(result_dir, "qpcr_primers.tsv")
    with table.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = list(reader.fieldnames or [])
        tm_column = _pick_column(
            columns, ("mean_temp", "mean_tm", "mean_temperature", "tm_mean", "temp_mean"),
        )
        scheme_column = _pick_column(columns, ("qpcr_scheme", "scheme"))
        role_column = _pick_column(columns, ("oligo_type", "primer_type", "role"))
        # Do not use the broad token "oligo": it can match "oligo_type",
        # whose values are just LEFT/RIGHT/PROBE rather than full IDs.
        id_column = _pick_column(
            columns, ("primer_name", "primer_id", "oligo_name", "name", "id"),
        )
        sequence_column = _pick_column(columns, ("seq", "sequence"))
        native_layout = scheme_column is not None and role_column is not None
        if tm_column is None or (not native_layout and id_column is None):
            raise ValueError(
                f"Cannot locate QPCR assay/oligo roles and mean Tm in {table}. "
                f"Available columns: {', '.join(columns)}"
            )
        records = list(reader)

    by_scheme: dict[str, dict[str, float]] = {}
    for index, row in enumerate(records, start=2):
        if native_layout:
            assert scheme_column is not None and role_column is not None
            scheme = str(row.get(scheme_column) or "").strip()
            role = str(row.get(role_column) or "").strip().upper()
        else:
            assert id_column is not None
            identifier = str(row.get(id_column) or "").strip()
            try:
                scheme, role = parse_varvamp_header(identifier)
            except ValueError:
                # Historical reports may include non-assay oligos; they are
                # ignored unless one of the selected schemes is incomplete.
                continue

        if scheme not in schemes:
            continue
        if role == "PROBE":
            continue
        if role not in {"LEFT", "RIGHT"}:
            raise ValueError(
                f"Invalid oligo role {role!r} for QPCR assay {scheme} "
                f"at {table.name}:{index}."
            )

        if sequence_column is not None:
            row_sequence = str(row.get(sequence_column) or "").strip().upper()
            expected_sequence = schemes[scheme][role].strip().upper()
            if row_sequence and row_sequence != expected_sequence:
                raise ValueError(
                    f"QPCR {scheme} {role} sequence in {table.name}:{index} "
                    "does not match the selected oligos.fasta."
                )

        value = str(row.get(tm_column) or "").strip()
        try:
            tm = float(value)
        except ValueError as error:
            raise ValueError(
                f"Invalid varVAMP {role} mean Tm for {scheme}: {value!r}."
            ) from error
        if not math.isfinite(tm) or not 0 < tm < 100:
            raise ValueError(f"Out-of-range varVAMP Tm for {scheme} {role}: {tm}.")
        found = by_scheme.setdefault(scheme, {})
        if role in found:
            raise ValueError(
                f"Duplicate {role} Tm for QPCR assay {scheme} in {table.name}."
            )
        found[role] = tm

    qpcr_sizes = _load_qpcr_amplicon_sizes(result_dir, schemes)
    metadata: dict[str, dict[str, int | float | str | None]] = {}
    for scheme in schemes:
        found = by_scheme.get(scheme, {})
        missing = {"LEFT", "RIGHT"} - found.keys()
        if missing:
            raise ValueError(
                f"Missing original varVAMP QPCR Tm for {scheme}: "
                f"{', '.join(sorted(missing))}. Source: {table}"
            )
        metadata[scheme] = {
            "forward_mean_tm": found["LEFT"],
            "reverse_mean_tm": found["RIGHT"],
            "amplicon_length": qpcr_sizes[scheme][0] if scheme in qpcr_sizes else None,
            "amplicon_size_source": (
                qpcr_sizes[scheme][1] if scheme in qpcr_sizes else "missing"
            ),
            "pool": "",
            "tm_source": "qpcr_primers.tsv:mean_temp",
        }
    return metadata


def prepare_single_or_tiled_files(
    result_dir: Path,
    assay_inputs_dir: Path,
    mode: str,
) -> dict[str, dict[str, str]]:
    """Prepare one primer FASTA per original SINGLE/TILED varVAMP assay."""
    primer_file = _resolve_varvamp_file(result_dir, "primers.tsv", "primer.tsv")
    assignment_file = _resolve_varvamp_file(
        result_dir,
        "primer_to_amplicon_assignment.tabular",
        "primer_to_amplicon_assignments.tabular",
    )
    primers = read_varvamp_primer_table(primer_file)
    pairs = read_varvamp_assignments(assignment_file, set(primers))
    metadata = load_varvamp_assay_metadata(result_dir)

    primer_dir = assay_inputs_dir / "primer_pairs"
    scheme_root = assay_inputs_dir / "schemes"
    primer_dir.mkdir(parents=True, exist_ok=True)
    scheme_root.mkdir(parents=True, exist_ok=True)

    schemes: dict[str, dict[str, str]] = {}
    for scheme, left_id, right_id in pairs:
        if scheme in schemes:
            raise ValueError(f"Duplicate VarVAMP assay ID: {scheme}")
        left_seq, right_seq = primers[left_id], primers[right_id]
        schemes[scheme] = {"LEFT": left_seq, "RIGHT": right_seq}
        records = [(f"{scheme}_LEFT", left_seq), (f"{scheme}_RIGHT", right_seq)]
        write_fasta(primer_dir / f"{scheme}_primers.fasta", records)
        write_fasta(scheme_root / scheme / "primers.fasta", records)

    # Keep metadata in a sidecar TSV, without changing the schemes dictionary.
    metadata_file = assay_inputs_dir / "assay_metadata.tsv"
    fields = (
        "scheme", "amplicon_length", "pool", "reference_start", "reference_end",
        "forward_mean_tm", "reverse_mean_tm",
    )
    with metadata_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for scheme in schemes:
            writer.writerow({"scheme": scheme, **metadata[scheme]})

    section("VarVAMP assay preparation")
    print(f"Mode             : {mode.upper()}")
    print(f"Available assays : {len(schemes)} primer pair(s)")
    if _run_management.VERBOSE:
        print(f"Metadata         : {compact_path(metadata_file)}")
    progress("Preparing validation input files")
    return schemes


def find_qpcr_oligos(result_dir: Path) -> Path:
    candidate = result_dir / "oligos.fasta"
    if candidate.is_file():
        return candidate.resolve()
    matches = sorted(result_dir.glob("*oligo*.fasta"))
    if matches:
        return matches[0].resolve()
    raise FileNotFoundError(f"No oligos.fasta was found inside {result_dir}.")


def find_oligos_fasta() -> Path:
    """Legacy helper to find an oligos FASTA in the current project."""
    cwd = Path.cwd()
    preferred = ("oligos.fasta", "oligos.fa", "qpcr_oligos.fasta", "varvamp_oligos.fasta")
    for name in preferred:
        path = cwd / name
        if path.is_file():
            return path.resolve()

    candidates: list[Path] = []
    for root in (cwd / "results", cwd / "work"):
        if not root.is_dir():
            continue
        for pattern in ("*oligo*.fasta", "*oligo*.fa"):
            candidates.extend(root.rglob(pattern))
    candidates = sorted({path.resolve() for path in candidates if path.is_file()})
    if not candidates:
        raise FileNotFoundError(
            "No oligos FASTA file was found automatically.\n"
            "Use a Workflow 01 assay-design manifest that points to the VarVAMP result directory."
        )
    if len(candidates) == 1:
        return candidates[0]

    print("\nSeveral oligos FASTA files were found:")
    for idx, path in enumerate(candidates, start=1):
        try:
            display = path.relative_to(cwd)
        except ValueError:
            display = path
        print(f"{idx}. {display}")
    while True:
        raw = input("Select the oligos FASTA file by number: ").strip()
        try:
            index = int(raw)
        except ValueError:
            print("Please enter one of the displayed numbers.")
            continue
        if 1 <= index <= len(candidates):
            return candidates[index - 1]
        print("Selection outside the available range.")


def group_schemes(records: list[tuple[str, str]]) -> dict[str, dict[str, str]]:
    """Group qPCR oligos by exact original varVAMP scheme identifier."""
    schemes: dict[str, dict[str, str]] = {}
    for header, sequence in records:
        scheme, kind = parse_varvamp_header(header)
        schemes.setdefault(scheme, {})
        if kind in schemes[scheme]:
            raise ValueError(f"Duplicate {kind} for scheme {scheme}")
        schemes[scheme][kind] = sequence
    return schemes


def prepare_varvamp_files(
    oligos_file: Path,
    assay_inputs_dir: Path,
) -> dict[str, dict[str, str]]:
    """Prepare qPCR primer and probe FASTA outputs without changing their names."""
    records = read_fasta(oligos_file)
    schemes = group_schemes(records)
    primer_dir = assay_inputs_dir / "primer_pairs"
    probe_dir = assay_inputs_dir / "probes"
    scheme_root = assay_inputs_dir / "schemes"
    for path in (primer_dir, probe_dir, scheme_root):
        path.mkdir(parents=True, exist_ok=True)

    all_primers: list[tuple[str, str]] = []
    all_probes: list[tuple[str, str]] = []
    manifest_rows: list[list[object]] = []
    for scheme in sorted(schemes):
        oligos = schemes[scheme]
        missing = [kind for kind in ("LEFT", "PROBE", "RIGHT") if kind not in oligos]
        if missing:
            raise ValueError(f"Scheme {scheme} is incomplete. Missing: {', '.join(missing)}")
        pair_records = [
            (f"{scheme}_LEFT", oligos["LEFT"]),
            (f"{scheme}_RIGHT", oligos["RIGHT"]),
        ]
        probe_records = [(f"{scheme}_PROBE", oligos["PROBE"])]
        write_fasta(primer_dir / f"{scheme}_primers.fasta", pair_records)
        write_fasta(probe_dir / f"{scheme}_probe.fasta", probe_records)
        all_primers.extend(pair_records)
        all_probes.extend(probe_records)

        one_dir = scheme_root / scheme
        write_fasta(one_dir / "primers.fasta", pair_records)
        write_fasta(one_dir / "probe.fasta", probe_records)
        with (one_dir / "scheme.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["scheme", "oligo_type", "sequence", "length"])
            for kind in ("LEFT", "PROBE", "RIGHT"):
                seq = oligos[kind]
                writer.writerow([scheme, kind, seq, len(seq)])

        manifest_rows.append(
            [scheme, oligos["LEFT"], oligos["PROBE"], oligos["RIGHT"],
             len(oligos["LEFT"]), len(oligos["PROBE"]), len(oligos["RIGHT"])]
        )

    write_fasta(primer_dir / "all_primers.fasta", all_primers)
    write_fasta(probe_dir / "all_probes.fasta", all_probes)
    with (assay_inputs_dir / "manifest.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "scheme", "left_sequence", "probe_sequence", "right_sequence",
            "left_length", "probe_length", "right_length",
        ])
        writer.writerows(manifest_rows)

    # The numbered selection menu displays individual oligo lengths once.
    section("VarVAMP assay preparation")
    print("Mode             : QPCR")
    print(f"Available assays : {len(schemes)} primer pair(s)")
    print(f"Probes           : {len(all_probes)}")
    if _run_management.VERBOSE:
        print(f"Oligos FASTA     : {compact_path(oligos_file)}")
    progress("Preparing validation input files")
    return schemes
