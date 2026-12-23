# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aymane Faham
"""Map TILED MFEprimer products and quantify per-genome sequence coverage.

This is a Workflow 02 post-validation stage; it does NOT re-run PCR
prediction. The individual mode can be called by the validation workflow.

Inputs from a finished TILED validation run:
    validation_manifest.json
    inputs/assay_sequences/assay_metadata.tsv
    database/retained/ or database/filtered/ FASTA (via manifest)
    mfeprimer/<scheme>/amplicons_all.tsv
    mfeprimer/<scheme>/amplicons_all.fasta (individual alignment only)

Without reference alignment, this module reports verified template-binding
intervals on the supplied validation sequences only. Reference-based locus
and partial-sequence assessments require PAF alignments with a CIGAR (cg:Z:).
Use --align to generate these with minimap2, or --paf to supply them.
Use --individual-align for a separate local alignment audit of existing
predicted product FASTA sequences against their own source genomes. This
mode does not use a design reference or consensus and writes separate files.
The optional --compact layout retains the alignment TSV, BED and provenance
JSON; derived tables are delegated to readers of the compact schema.

Coordinates: all in-memory intervals and BED are 0-based, half-open.
MFEprimer BindingStart1/BindingEnd1 are 1-based inclusive. They describe
TEMPLATE-binding spans, not synthetic PCR products including unpaired 5' tails.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import subprocess
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from .fasta import read_fasta, read_fasta_with_full_headers
from .run_management import portable_project_path, sha256_file

Interval = tuple[int, int]
_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_MAPPING_COLUMNS = [
    "Scheme", "AmpID", "HitID", "ProductClass", "ProductSizeBp",
    "BindingStatus", "BindingStart0", "BindingEnd0", "SizePass",
    "CoverageEligible", "ExpectedSizeBp", "SizeMarginMinBp",
    "SizeMarginMaxBp", "SizeMarginPass", "ExpectedReferenceStart0",
    "ExpectedReferenceEnd0", "ReferenceProjectedBp", "ReferenceLocusOverlapBp",
    "LocusClassification", "SourceMFEprimerTSV",
]
_RECOVERY_COLUMNS = [
    "HitID", "SequenceLengthBp", "Scheme", "Pool", "ExpectedSizeBp",
    "ReferenceStart0", "ReferenceEnd0", "ReferenceAlignedBp",
    "ReferenceAlignedFraction", "ReferenceRegionStatus", "TargetProducts",
    "ValidBindingProducts", "ExpectedLocusProducts", "ExpectedLocusSizePass",
    "AssayStatus",
]
_GENOME_COLUMNS = [
    "HitID", "SequenceLengthBp", "LocalTargetBindingCoveredBp",
    "LocalTargetBindingBreadthPercent", "ReferenceAlignmentStatus",
    "ReferenceAlignedBp", "ReferenceLengthBp", "ReferenceAlignedPercent",
    "ExpectedLocusCoveredReferenceBp", "ExpectedLocusBreadthOfReferencePercent",
    "ExpectedLocusBreadthOfAlignedRegionPercent", "AssessableAssays",
    "RecoveredLocusAssays", "RecoveredLocusSizePassAssays",
]


@dataclass(frozen=True)
class Assay:
    name: str
    size: int
    start: int  # design-reference start, 0-based inclusive
    end: int  # design-reference end, 0-based exclusive
    pool: str
    size_band: Interval | None = None


@dataclass(frozen=True)
class Product:
    scheme: str
    amp_id: int
    hitid: str
    product_class: str
    size: int
    binding: Interval | None
    binding_status: str
    size_pass: bool
    eligible: bool
    source: Path


@dataclass(frozen=True)
class MatchBlock:
    """Exact one-to-one reference/query segment from a PAF CIGAR M/=/X op."""

    query: Interval  # query FASTA, forward-strand coordinates
    reference: Interval
    strand: str


def merge_intervals(intervals: Iterable[Interval]) -> list[Interval]:
    """Coalesce overlapping or adjacent 0-based half-open intervals."""
    merged: list[list[int]] = []
    for start, end in sorted(intervals):
        if start < 0 or end < start:
            raise ValueError(f"Invalid interval [{start}, {end}).")
        if start == end:
            continue
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(start, end) for start, end in merged]


def interval_bases(intervals: Iterable[Interval]) -> int:
    return sum(end - start for start, end in merge_intervals(intervals))


def overlap(interval: Interval, region: Interval) -> Interval | None:
    start, end = max(interval[0], region[0]), min(interval[1], region[1])
    return (start, end) if end > start else None


def complement(intervals: Iterable[Interval], length: int) -> list[Interval]:
    """Find uncovered intervals within [0, length)."""
    if length < 0:
        raise ValueError("Sequence length must not be negative.")
    result: list[Interval] = []
    pos = 0
    for start, end in merge_intervals(intervals):
        if end > length:
            raise ValueError(f"Interval [{start}, {end}) exceeds length {length}.")
        if start > pos:
            result.append((pos, start))
        pos = end
    if pos < length:
        result.append((pos, length))
    return result


def subtract_intervals(source: Iterable[Interval], removed: Iterable[Interval]) -> list[Interval]:
    """Return portions of source not covered by removed intervals."""
    cuts = merge_intervals(removed)
    output: list[Interval] = []
    for start, end in merge_intervals(source):
        cursor = start
        for cut_start, cut_end in cuts:
            if cut_end <= cursor:
                continue
            if cut_start >= end:
                break
            if cut_start > cursor:
                output.append((cursor, min(cut_start, end)))
            cursor = min(end, max(cursor, cut_end))
            if cursor >= end:
                break
        if cursor < end:
            output.append((cursor, end))
    return output


def _read_tsv(path: Path, required: set[str]) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required TILED file does not exist: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns: {', '.join(sorted(missing))}")
        return list(reader)


def _save_tsv(path: Path, columns: list[str], rows: Iterable[Iterable[object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(columns)
        for row in rows:
            values = list(row)
            if len(values) != len(columns):
                raise RuntimeError(f"{path.name}: {len(values)} values, {len(columns)} columns.")
            writer.writerow(values)


def _resolve_path(raw: str | Path, project_root: Path) -> Path:
    path = Path(raw).expanduser()
    return (path if path.is_absolute() else project_root / path).resolve()


def _load_run(run_dir: Path, project_root: Path) -> tuple[dict, dict[str, int], list[str], Path]:
    manifest_path = run_dir / "validation_manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Validation manifest not found: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("The validation manifest must be an object.")
    mode = str(manifest.get("parent_design", {}).get("mode", "")).lower()
    if mode != "tiled":
        raise ValueError(f"This stage requires TILED validation, found {mode!r}.")
    selected = manifest.get("selected_assays")
    if not isinstance(selected, list) or not selected or len(set(selected)) != len(selected):
        raise ValueError("Validation manifest has an invalid selected_assays list.")

    db = manifest.get("validation_database", {})
    source = db.get("retained_fasta_permanent") or db.get("retained_fasta")
    if not source:
        raise ValueError("Validation manifest has no retained FASTA path.")
    fasta_path = _resolve_path(str(source), project_root)
    sequences = {hitid: len(seq) for hitid, seq in read_fasta(fasta_path)}
    return manifest, sequences, selected, fasta_path


def _load_assays(run_dir: Path, selected: list[str]) -> dict[str, Assay]:
    metadata_file = run_dir / "inputs" / "assay_sequences" / "assay_metadata.tsv"
    rows = _read_tsv(metadata_file, {
        "scheme", "amplicon_length", "pool", "reference_start", "reference_end",
    })
    tm_file = run_dir / "mfeprimer" / "mfeprimer_tm_parameters.tsv"
    bands: dict[str, Interval] = {}
    if tm_file.is_file():
        for item in _read_tsv(tm_file, {
            "scheme", "size_margin_min_bp", "size_margin_max_bp",
        }):
            a, b = item["size_margin_min_bp"].strip(), item["size_margin_max_bp"].strip()
            if a and b:
                scheme = item["scheme"]
                if scheme in bands:
                    raise ValueError(f"Duplicate size-margin settings for {scheme}.")
                bands[scheme] = (int(a), int(b))
    assays: dict[str, Assay] = {}
    for item in rows:
        scheme = item["scheme"].strip()
        if not scheme or scheme in assays:
            raise ValueError(f"Missing/duplicate assay identifier: {scheme!r}.")
        expected = int(item["amplicon_length"])
        start, end = int(item["reference_start"]) - 1, int(item["reference_end"])
        if expected <= 0 or start < 0 or end - start != expected:
            raise ValueError(f"Inconsistent reference coordinates/size for {scheme}.")
        band = bands.get(scheme)
        if band and not (0 <= band[0] <= expected <= band[1]):
            raise ValueError(f"Invalid expected-size band for {scheme}: {band}.")
        assays[scheme] = Assay(scheme, expected, start, end, item["pool"], band)
    missing = set(selected) - assays.keys()
    if missing:
        raise ValueError(f"Missing TILED assay metadata: {', '.join(sorted(missing))}.")
    return {scheme: assays[scheme] for scheme in selected}


def _load_products(run_dir: Path, assays: dict[str, Assay], sequences: dict[str, int]) -> list[Product]:
    products: list[Product] = []
    required = {
        "AmpID", "HitID", "ProductClass", "Size", "SizePass", "CoverageEligible",
        "BindingStatus", "BindingStart1", "BindingEnd1",
    }
    for scheme in assays:
        filename = run_dir / "mfeprimer" / scheme / "amplicons_all.tsv"
        seen: set[int] = set()
        for row in _read_tsv(filename, required):
            amp_id = int(row["AmpID"])
            hitid = row["HitID"].strip()
            if amp_id <= 0 or amp_id in seen:
                raise ValueError(f"Duplicate/invalid AmpID {amp_id} for {scheme}.")
            seen.add(amp_id)
            if hitid not in sequences:
                raise ValueError(f"MFEprimer HitID {hitid!r} not found in retained FASTA.")
            size = int(row["Size"])
            if size <= 0:
                raise ValueError(f"Invalid MFEprimer product size: {scheme} Amp_{amp_id}.")
            status = row["BindingStatus"].strip()
            start_raw, end_raw = row["BindingStart1"].strip(), row["BindingEnd1"].strip()
            binding = None
            if start_raw and end_raw:
                start, end = int(start_raw) - 1, int(end_raw)
                if start < 0 or end <= start or end > sequences[hitid]:
                    raise ValueError(
                        f"Binding coordinates out of FASTA bounds: {scheme} Amp_{amp_id} "
                        f"{hitid} [{start}, {end}) / {sequences[hitid]}."
                    )
                binding = (start, end)
            if status == "VALIDATED" and binding is None:
                raise ValueError(f"Validated binding without coordinates: {scheme} Amp_{amp_id}.")
            if row["ProductClass"] not in {"TARGET", "SELF_PRIMING", "CROSS_SCHEME", "OTHER"}:
                raise ValueError(f"Unknown product class for {scheme} Amp_{amp_id}.")
            products.append(Product(
                scheme, amp_id, hitid, row["ProductClass"], size, binding,
                status, row["SizePass"] == "YES", row["CoverageEligible"] == "YES",
                filename,
            ))
    return products


def _cigar_blocks(
    cigar: str, *, qlen: int, qstart: int, qend: int,
    ref_start: int, ref_end: int, strand: str,
) -> list[MatchBlock]:
    """Map match blocks exactly, including reverse-strand and indel handling."""
    if strand not in {"+", "-"}:
        raise ValueError(f"Invalid PAF strand {strand!r}.")
    query_offset, ref_pos = 0, ref_start
    pos = 0
    blocks: list[MatchBlock] = []
    for match in _CIGAR_RE.finditer(cigar):
        if match.start() != pos:
            raise ValueError(f"Invalid PAF CIGAR token at {pos}: {cigar!r}.")
        length, op = int(match.group(1)), match.group(2)
        if length < 1:
            raise ValueError(f"Invalid zero-length CIGAR operation: {cigar!r}.")
        if op in {"M", "=", "X"}:
            query = (
                (qstart + query_offset, qstart + query_offset + length)
                if strand == "+"
                else (qend - query_offset - length, qend - query_offset)
            )
            blocks.append(MatchBlock(query, (ref_pos, ref_pos + length), strand))
            query_offset += length
            ref_pos += length
        elif op == "I":
            query_offset += length
        elif op in {"D", "N"}:
            ref_pos += length
        else:
            # PAF -c describes the aligned region only; clipping/padding
            # would need extra coordinate conventions and must not be guessed.
            raise ValueError(f"Unsupported CIGAR operation {op!r}; use minimap2 -c.")
        pos = match.end()
    if not cigar or pos != len(cigar):
        raise ValueError(f"Malformed/empty PAF CIGAR: {cigar!r}.")
    if query_offset != qend - qstart or ref_pos != ref_end:
        raise ValueError(
            "PAF CIGAR consumption disagrees with query/reference intervals: "
            f"{cigar}, query {query_offset}/{qend - qstart}, "
            f"reference {ref_pos}/{ref_end}."
        )
    if any(a < 0 or b > qlen or a >= b for block in blocks for a, b in [block.query]):
        raise ValueError("PAF CIGAR produced an invalid query interval.")
    return blocks


def read_paf(
    paf_file: Path, sequences: dict[str, int],
    reference_id: str, reference_length: int, min_mapq: int = 0,
) -> dict[str, list[MatchBlock]]:
    """Read minimap2 -c query-genome -> target-reference PAF alignments."""
    blocks: dict[str, list[MatchBlock]] = defaultdict(list)
    with paf_file.open("r", encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                raise ValueError(f"Invalid PAF line {line_no}: fewer than 12 columns.")
            qname = fields[0]
            if qname not in sequences:
                raise ValueError(f"Unknown validation HitID in PAF: {qname!r}.")
            if fields[5] != reference_id:
                raise ValueError(
                    f"Unexpected PAF reference {fields[5]!r}; expected {reference_id!r}."
                )
            try:
                qlen, qstart, qend = map(int, (fields[1], fields[2], fields[3]))
                rlen, rstart, rend = map(int, (fields[6], fields[7], fields[8]))
                mapq = int(fields[11])
            except ValueError as error:
                raise ValueError(f"Invalid PAF numeric fields at line {line_no}.") from error
            if (qlen != sequences[qname] or rlen != reference_length
                    or not (0 <= qstart < qend <= qlen)
                    or not (0 <= rstart < rend <= rlen)):
                raise ValueError(f"PAF coordinates/lengths inconsistent at line {line_no}.")
            if mapq < min_mapq:
                continue
            tags = fields[12:]
            cigar = next((tag[5:] for tag in tags if tag.startswith("cg:Z:")), None)
            if cigar is None:
                raise ValueError(
                    f"PAF line {line_no} has no cg:Z: CIGAR; generate with minimap2 -c."
                )
            blocks[qname].extend(_cigar_blocks(
                cigar, qlen=qlen, qstart=qstart, qend=qend,
                ref_start=rstart, ref_end=rend, strand=fields[4],
            ))
    return dict(blocks)


def project_to_reference(binding: Interval, blocks: list[MatchBlock]) -> list[Interval]:
    """Project a query-binding interval through CIGAR M/=/X blocks."""
    projected: list[Interval] = []
    for block in blocks:
        cut = overlap(binding, block.query)
        if cut is None:
            continue
        q0 = block.query[0]
        if block.strand == "+":
            start = block.reference[0] + cut[0] - q0
            end = block.reference[0] + cut[1] - q0
        else:
            start = block.reference[1] - (cut[1] - q0)
            end = block.reference[1] - (cut[0] - q0)
        projected.append((start, end))
    return merge_intervals(projected)


def _reference_fasta(
    run_dir: Path, manifest: dict, project_root: Path,
    provided: Path | None,
) -> Path | None:
    if provided is not None:
        return provided.resolve()
    raw = manifest.get("parent_design", {}).get("varvamp_result_dir")
    if not raw:
        return None
    candidate = _resolve_path(str(raw), project_root) / "ambiguous_consensus.fasta"
    return candidate if candidate.is_file() else None


def _run_minimap2(reference: Path, fasta: Path, paf: Path, threads: int) -> None:
    if shutil.which("minimap2") is None:
        raise RuntimeError(
            "minimap2 was not found. Install via 'conda install -c bioconda minimap2' "
            "or supply a precomputed --paf generated with minimap2 -c."
        )
    command = [
        "minimap2", "-x", "asm10", "-c", "--secondary=no", "-t", str(threads),
        str(reference), str(fasta),
    ]
    with paf.open("w", encoding="utf-8") as handle:
        try:
            subprocess.run(command, stdout=handle, check=True)
        except (OSError, subprocess.CalledProcessError) as error:
            paf.unlink(missing_ok=True)
            raise RuntimeError(f"minimap2 reference alignment failed: {error}") from error


def run_tiled_mapping(
    validation_run: Path,
    *,
    project_root: Path | None = None,
    output_dir: Path | None = None,
    reference_fasta: Path | None = None,
    paf_file: Path | None = None,
    align: bool = False,
    threads: int = 4,
    min_mapq: int = 0,
    min_region_fraction: float = 0.95,
    min_locus_fraction: float = 0.80,
) -> dict[str, object]:
    """Analyze a completed TILED validation run and return generated paths.

    Without PAF, no expected genomic locus is called positive/negative.
    With PAF, reference-region presence and product locus classification are
    based on exact CIGAR-projected aligned blocks, not naive offset matching.
    Size bands are separate from both PCR existence and locus classification.
    """
    if align and paf_file is not None:
        raise ValueError("Choose --align OR --paf, not both.")
    if threads < 1 or min_mapq < 0 or min_mapq > 60:
        raise ValueError("Invalid threads or PAF mapping-quality threshold.")
    if not (0.0 < min_region_fraction <= 1 and 0.0 < min_locus_fraction <= 1):
        raise ValueError("Region and product overlap fractions must be in (0, 1].")
    run_dir = validation_run.expanduser().resolve()
    root = (project_root or Path.cwd()).expanduser().resolve()
    output = (output_dir or run_dir / "tiled_mapping").expanduser().resolve()
    manifest, sequences, selected, fasta = _load_run(run_dir, root)
    assays = _load_assays(run_dir, selected)
    products = _load_products(run_dir, assays, sequences)

    ref_file = _reference_fasta(run_dir, manifest, root, reference_fasta)
    ref_id: str | None = None
    ref_len: int | None = None
    if ref_file is not None:
        records = read_fasta(ref_file)
        if len(records) != 1:
            raise ValueError("Reference FASTA must contain exactly one design reference.")
        ref_id, ref_seq = records[0]
        ref_len = len(ref_seq)
        if max(assay.end for assay in assays.values()) > ref_len:
            raise ValueError("VarVAMP design intervals exceed the reference FASTA length.")
    if (align or paf_file is not None) and ref_file is None:
        raise ValueError(
            "Reference alignment requires --reference-fasta or "
            "<varvamp>/ambiguous_consensus.fasta."
        )

    output.mkdir(parents=True, exist_ok=True)
    selected_paf: Path | None = None
    if align:
        selected_paf = output / "reference_alignment.paf"
        _run_minimap2(ref_file, fasta, selected_paf, threads)  # type: ignore[arg-type]
    elif paf_file is not None:
        selected_paf = paf_file.expanduser().resolve()
        if not selected_paf.is_file():
            raise FileNotFoundError(f"Reference PAF does not exist: {selected_paf}")

    blocks = (
        read_paf(selected_paf, sequences, ref_id, ref_len, min_mapq)
        if selected_paf is not None else {}
    )  # type: ignore[arg-type]
    has_reference_mapping = selected_paf is not None
    products_by_assay: dict[tuple[str, str], list[Product]] = defaultdict(list)
    for product in products:
        products_by_assay[(product.hitid, product.scheme)].append(product)

    per_product: list[list[object]] = []
    per_assay: list[list[object]] = []
    per_genome: list[list[object]] = []
    matrix: list[list[object]] = []
    local_bed: list[list[object]] = []
    reference_bed: list[list[object]] = []
    gaps: list[list[object]] = []
    counts = Counter()
    # A TILED panel is not expected to cover positions outside its selected
    # design intervals. Keep those positions out of "panel dropout" metrics.
    panel_reference_intervals = merge_intervals(
        (assay.start, assay.end) for assay in assays.values()
    )

    # Products are examined separately to keep classification transparent.
    # Only validated binding coordinates from the MFEprimer parser can be mapped.
    product_calls: dict[tuple[str, str, int], str] = {}
    product_size_ok: dict[tuple[str, str, int], bool | None] = {}
    expected_ref_intervals: dict[str, list[Interval]] = defaultdict(list)
    local_target_intervals: dict[str, list[Interval]] = defaultdict(list)
    for product in products:
        assay = assays[product.scheme]
        key = (product.hitid, product.scheme, product.amp_id)
        size_ok = (
            assay.size_band[0] <= product.size <= assay.size_band[1]
            if assay.size_band is not None else None
        )
        product_size_ok[key] = size_ok
        projected: list[Interval] = []
        locus_overlap: list[Interval] = []

        if product.product_class != "TARGET":
            call = "NON_TARGET_CLASS"
        elif not product.size_pass:
            call = "EXCLUDED_BY_GLOBAL_SIZE_FILTER"
        elif product.binding_status != "VALIDATED" or product.binding is None:
            call = "BINDING_COORDINATES_UNVERIFIED"
        else:
            local_target_intervals[product.hitid].append(product.binding)
            local_bed.append([
                product.hitid, product.binding[0], product.binding[1],
                f"{product.scheme}|Amp_{product.amp_id}|TARGET", 0, ".",
            ])
            if not has_reference_mapping:
                call = "REFERENCE_NOT_ASSESSED"
            elif not blocks.get(product.hitid):
                call = "REFERENCE_SEQUENCE_UNMAPPED"
            else:
                projected = project_to_reference(product.binding, blocks[product.hitid])
                locus_overlap = [
                    cut for region in projected
                    if (cut := overlap(region, (assay.start, assay.end))) is not None
                ]
                projected_bp = interval_bases(projected)
                overlap_bp = interval_bases(locus_overlap)
                site_bp = product.binding[1] - product.binding[0]
                aligned_locus_bp = interval_bases(
                    cut for block in blocks[product.hitid]
                    if (cut := overlap(block.reference, (assay.start, assay.end))) is not None
                )
                if aligned_locus_bp < min_region_fraction * assay.size:
                    call = "REFERENCE_LOCUS_PARTIALLY_ALIGNED"
                elif projected_bp < min_region_fraction * site_bp:
                    call = "PRODUCT_MAPPING_PARTIAL"
                elif (overlap_bp >= min_locus_fraction * assay.size
                      and overlap_bp >= min_locus_fraction * projected_bp):
                    call = "EXPECTED_LOCUS"
                    # A size-band failure remains visible and is not removed.
                    if size_ok is not False:
                        expected_ref_intervals[product.hitid].extend(locus_overlap)
                        for start, end in locus_overlap:
                            reference_bed.append([
                                ref_id, start, end,
                                f"{product.hitid}|{product.scheme}|Amp_{product.amp_id}",
                                0, ".",
                            ])
                else:
                    call = "OFF_EXPECTED_LOCUS"
        product_calls[key] = call
        per_product.append([
            product.scheme, product.amp_id, product.hitid, product.product_class,
            product.size, product.binding_status,
            product.binding[0] if product.binding else "",
            product.binding[1] if product.binding else "",
            "YES" if product.size_pass else "NO",
            "YES" if product.eligible else "NO",
            assay.size,
            assay.size_band[0] if assay.size_band else "",
            assay.size_band[1] if assay.size_band else "",
            "NOT_SET" if size_ok is None else "YES" if size_ok else "NO",
            assay.start, assay.end,
            interval_bases(projected), interval_bases(locus_overlap),
            call, portable_project_path(product.source),
        ])
        counts[call] += 1

    # Include EVERY retained validation sequence, even one with no PCR product.
    for hitid, length in sequences.items():
        hit_blocks = blocks.get(hitid, [])
        ref_aligned = merge_intervals(block.reference for block in hit_blocks)
        aligned_ref_bp = interval_bases(ref_aligned)
        local_binding = merge_intervals(local_target_intervals.get(hitid, []))
        local_covered_bp = interval_bases(local_binding)
        ref_covered = merge_intervals(expected_ref_intervals.get(hitid, []))
        ref_covered_bp = interval_bases(ref_covered)
        per_scheme_status: list[str] = []
        assessable = recovered = recovered_size = 0
        for scheme in selected:
            assay = assays[scheme]
            interval = (assay.start, assay.end)
            aligned_bp = interval_bases(
                cut for region in ref_aligned
                if (cut := overlap(region, interval)) is not None
            )
            aligned_fraction = aligned_bp / assay.size
            if not has_reference_mapping:
                region_status = "NOT_ASSESSED"
            elif not hit_blocks:
                region_status = "UNMAPPED_SEQUENCE"
            elif aligned_bp == 0:
                region_status = "REGION_NOT_ALIGNED"
            elif aligned_fraction < min_region_fraction:
                region_status = "REGION_PARTIALLY_ALIGNED"
            else:
                region_status = "REGION_ASSESSABLE"
                assessable += 1

            these = products_by_assay.get((hitid, scheme), [])
            targets = [p for p in these if p.product_class == "TARGET"]
            valid_bindings = [
                p for p in targets
                if p.size_pass and p.binding_status == "VALIDATED" and p.binding
            ]
            locus_products = [
                p for p in valid_bindings
                if product_calls[(hitid, scheme, p.amp_id)] == "EXPECTED_LOCUS"
            ]
            locus_size_pass = [
                p for p in locus_products
                if product_size_ok[(hitid, scheme, p.amp_id)] is True
            ]
            if region_status != "REGION_ASSESSABLE":
                assay_status = region_status
            elif locus_size_pass:
                assay_status = "RECOVERED_LOCUS_AND_SIZE"
                recovered += 1
                recovered_size += 1
            elif locus_products:
                assay_status = (
                    "RECOVERED_LOCUS_SIZE_NOT_TESTED"
                    if assay.size_band is None else "RECOVERED_LOCUS_OUTSIDE_SIZE_BAND"
                )
                recovered += 1
            else:
                assay_status = "NO_EXPECTED_LOCUS_PRODUCT"
            per_scheme_status.append(assay_status)
            per_assay.append([
                hitid, length, scheme, assay.pool, assay.size, assay.start, assay.end,
                aligned_bp if has_reference_mapping else "",
                f"{aligned_fraction:.5f}" if has_reference_mapping else "",
                region_status, len(targets), len(valid_bindings),
                len(locus_products), len(locus_size_pass), assay_status,
            ])
            counts[f"assay:{assay_status}"] += 1

        for start, end in complement(local_binding, length):
            gaps.append([hitid, "LOCAL_FASTA", start, end, "LOCAL_TARGET_BINDING_UNCOVERED"])
        if has_reference_mapping and ref_len is not None:
            # Reference gaps that were aligned are distinguishable from
            # reference regions missing/unmapped in partial FASTA records.
            assessed_panel_segments = [
                cut for aligned in ref_aligned for panel in panel_reference_intervals
                if (cut := overlap(aligned, panel)) is not None
            ]
            for start, end in subtract_intervals(assessed_panel_segments, ref_covered):
                gaps.append([hitid, "DESIGN_REFERENCE", start, end, "ALIGNED_PANEL_REGION_UNCOVERED"])
            for start, end in subtract_intervals(ref_aligned, panel_reference_intervals):
                gaps.append([hitid, "DESIGN_REFERENCE", start, end, "ALIGNED_OUTSIDE_SELECTED_PANEL"])
            for start, end in complement(ref_aligned, ref_len):
                gaps.append([hitid, "DESIGN_REFERENCE", start, end, "UNALIGNED_NO_CONCLUSION"])
        mapping_status = (
            "NOT_ASSESSED" if not has_reference_mapping
            else "UNMAPPED" if not hit_blocks
            else "REFERENCE_NEAR_COMPLETE" if ref_len and aligned_ref_bp >= 0.95 * ref_len
            else "REFERENCE_PARTIAL"
        )
        per_genome.append([
            hitid, length, local_covered_bp,
            round(100 * local_covered_bp / length, 4), mapping_status,
            aligned_ref_bp if has_reference_mapping else "",
            ref_len if ref_len is not None else "",
            round(100 * aligned_ref_bp / ref_len, 4) if has_reference_mapping and ref_len else "",
            ref_covered_bp if has_reference_mapping else "",
            round(100 * ref_covered_bp / ref_len, 4) if hit_blocks and ref_len else "",
            round(100 * ref_covered_bp / aligned_ref_bp, 4) if aligned_ref_bp else "",
            assessable, recovered, recovered_size,
        ])
        matrix.append([hitid, *per_scheme_status])

    mapping_file = output / "tiled_product_mapping.tsv"
    recovery_file = output / "tiled_recovery_by_hitid.tsv"
    genome_file = output / "tiled_genome_coverage.tsv"
    matrix_file = output / "tiled_recovery_matrix.tsv"
    local_bed_file = output / "tiled_target_binding_local.bed"
    reference_bed_file = output / "tiled_expected_locus_reference.bed"
    gaps_file = output / "tiled_uncovered_regions.tsv"
    summary_file = output / "tiled_mapping_summary.json"
    _save_tsv(mapping_file, _MAPPING_COLUMNS, per_product)
    _save_tsv(recovery_file, _RECOVERY_COLUMNS, per_assay)
    _save_tsv(genome_file, _GENOME_COLUMNS, per_genome)
    _save_tsv(matrix_file, ["HitID", *selected], matrix)
    _save_tsv(gaps_file, ["HitID", "CoordinateSystem", "Start0", "End0", "Interpretation"], gaps)

    # BED must have no header for IGV/BED tools.
    for bed_file, rows in ((local_bed_file, local_bed), (reference_bed_file, reference_bed)):
        with bed_file.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerows(rows)

    summary = {
        "schema_version": 1,
        "stage": "tiled_mapping",
        "reference_alignment_executed": has_reference_mapping,
        "reference_interpretation": (
            "CIGAR-projected PAF to the VarVAMP design reference"
            if has_reference_mapping else "NOT_ASSESSED: no reference PAF provided"
        ),
        "validation_sequences": len(sequences),
        "selected_assays": selected,
        "predicted_products": len(products),
        "locus_assessment_thresholds": {
            "min_reference_region_aligned_fraction": min_region_fraction,
            "min_product_expected_locus_overlap_fraction": min_locus_fraction,
        },
        "counts": dict(counts),
        "input_paths": {
            "validation_manifest": portable_project_path(run_dir / "validation_manifest.json"),
            "validation_fasta": portable_project_path(fasta),
            "validation_fasta_sha256": sha256_file(fasta),
            "design_reference": portable_project_path(ref_file) if ref_file else None,
            "reference_paf": portable_project_path(selected_paf) if selected_paf else None,
        },
        "outputs": {
            "product_mapping": portable_project_path(mapping_file),
            "assay_recovery": portable_project_path(recovery_file),
            "genome_coverage": portable_project_path(genome_file),
            "recovery_matrix": portable_project_path(matrix_file),
            "local_binding_bed": portable_project_path(local_bed_file),
            "reference_locus_bed": portable_project_path(reference_bed_file),
            "uncovered_regions": portable_project_path(gaps_file),
        },
        "limitations": [
            "Binding spans describe template coordinates, not synthesized 5-prime overhangs.",
            "Role-based TARGET is not proof of the expected reference locus.",
            "Sequence-length-only classification is not evidence of a complete genome.",
            "Without reference alignment, partial/absent regions cannot be classified.",
            "Reference alignment does not prove laboratory amplification.",
            "Mapped reference regions outside the selected panel are not panel dropout.",
            "Mapping ambiguity and PAF alignment quality require manual inspection.",
            "Multiplex cross-primer products and pool interaction QC are not evaluated here.",
        ],
    }
    summary_file.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"TILED mapping: {len(sequences)} sequences, {len(selected)} assays, {len(products)} products")
    print(f"Reference locus analysis: {'YES' if has_reference_mapping else 'NO (unassessed)'}")
    print(f"Output: {output}")
    return {
        "product_mapping": mapping_file,
        "assay_recovery": recovery_file,
        "genome_coverage": genome_file,
        "recovery_matrix": matrix_file,
        "local_binding_bed": local_bed_file,
        "reference_locus_bed": reference_bed_file,
        "uncovered_regions": gaps_file,
        "summary": summary_file,
        "reference_alignment_executed": has_reference_mapping,
    }


# Individual alignment is a separate computational audit. It does not alter
# the existing reference-based or MFEprimer-coordinate reports.
_INDIVIDUAL_COLUMNS = [
    "HitID", "Scheme", "Pool", "AmpID", "ProductClass", "SizePass",
    "CoverageEligible", "ReportedProductSizeBp", "AmpliconSequenceLengthBp",
    "SizeMetadataMatchesSequence", "MFEprimerBindingStatus",
    "MFEprimerBindingStart0", "MFEprimerBindingEnd0",
    "AlignmentStatus", "AlignmentNote", "Strand", "GenomeStart0", "GenomeEnd0",
    "QueryStart0", "QueryEnd0", "AlignedGenomeBp", "AlignedQueryBp",
    "QueryMappedPercent", "ExactACGTMatches", "AmbiguousPairedBases",
    "ExactACGTMatchPercent", "AlignmentScore", "OuterSpanAgreement",
    "IncludedInTargetBreadth",
]


@dataclass(frozen=True)
class IndividualAlignment:
    status: str
    note: str = ""
    strand: str = ""
    blocks: tuple[Interval, ...] = ()
    query_span: Interval | None = None
    query_bp: int = 0
    exact_matches: int = 0
    ambiguous_pairs: int = 0
    score: float | None = None


def _load_amplicon_sequences(
    run_dir: Path, products: list[Product], selected: list[str],
) -> tuple[dict[tuple[str, int], str], list[Path]]:
    """Match each exported product FASTA record to its original TSV record."""
    by_scheme: dict[str, dict[int, Product]] = defaultdict(dict)
    for product in products:
        by_scheme[product.scheme][product.amp_id] = product

    result: dict[tuple[str, int], str] = {}
    paths: list[Path] = []
    for scheme in selected:
        path = run_dir / "mfeprimer" / scheme / "amplicons_all.fasta"
        paths.append(path)
        if not path.is_file():
            raise FileNotFoundError(f"Required product FASTA not found: {path}")
        expected = by_scheme[scheme]
        # MFEprimer writes a zero-byte FASTA for an assay with no products.
        records = read_fasta_with_full_headers(path) if path.stat().st_size else []
        seen: set[int] = set()
        for header, sequence in records:
            match = re.fullmatch(r"Amp_(\d+)\|HitID=.+\|Scheme=.+\|Pair=.+\|Size=\d+", header)
            if not match:
                raise ValueError(f"Unexpected product FASTA header in {path}: {header!r}")
            amp_id = int(match.group(1))
            if amp_id in seen or amp_id not in expected:
                raise ValueError(f"Duplicate/unknown product {scheme}/Amp_{amp_id} in {path}")
            product = expected[amp_id]
            prefix = f"Amp_{amp_id}|HitID={product.hitid}|Scheme={scheme}|Pair="
            suffix = f"|Size={product.size}"
            if not header.startswith(prefix) or not header.endswith(suffix):
                raise ValueError(f"Product FASTA/TSV identity mismatch: {scheme}/Amp_{amp_id}")
            seen.add(amp_id)
            result[(scheme, amp_id)] = sequence
        if seen != set(expected):
            missing = sorted(set(expected) - seen)
            raise ValueError(f"Missing product FASTA records in {path}: {missing[:10]}")
    return result, paths


def _audit_individual_alignment(
    genome: str, amplicon: str, aligner: object,
) -> IndividualAlignment:
    """Align an already predicted product only to its recorded source sequence.

    Retain unique optimal placements. Equal-scoring alternatives are reported
    as ambiguous rather than choosing a position arbitrarily.
    """
    from Bio.Seq import reverse_complement

    candidates = (("+", amplicon), ("-", str(reverse_complement(amplicon))))
    scores = [float(aligner.score(genome, query)) for _, query in candidates]
    best = max(scores)
    if best <= 0.0:
        return IndividualAlignment("NO_ALIGNMENT", "No positive local alignment score", score=best)
    if abs(scores[0] - scores[1]) <= aligner.epsilon:
        return IndividualAlignment("AMBIGUOUS_ALIGNMENT", "Equal optimal scores on both strands", score=best)

    strand, query = candidates[scores.index(best)]
    alignments = aligner.align(genome, query)
    try:
        count = len(alignments)
    except OverflowError:
        return IndividualAlignment("AMBIGUOUS_ALIGNMENT", "Too many optimal alignments to count", score=best)
    if count != 1:
        return IndividualAlignment(
            "AMBIGUOUS_ALIGNMENT" if count > 1 else "NO_ALIGNMENT",
            f"{count} optimal placements on the best strand", score=best,
        )

    alignment = alignments[0]
    target_blocks, query_blocks = alignment.aligned
    blocks: list[Interval] = []
    query_ranges: list[Interval] = []
    exact = ambiguous = paired = 0
    for (a, b), (c, d) in zip(target_blocks, query_blocks, strict=True):
        start, end, qstart, qend = map(int, (a, b, c, d))
        if not (0 <= start < end <= len(genome) and 0 <= qstart < qend <= len(query)):
            raise RuntimeError("Individual alignment produced invalid coordinates.")
        if end - start != qend - qstart:
            raise RuntimeError("Individual alignment returned unequal paired blocks.")
        blocks.append((start, end))
        query_ranges.append((qstart, qend))
        paired += end - start
        for base_a, base_b in zip(genome[start:end], query[qstart:qend], strict=True):
            if base_a not in "ACGT" or base_b not in "ACGT":
                ambiguous += 1
            elif base_a == base_b:
                exact += 1

    if not blocks or not paired:
        return IndividualAlignment("NO_ALIGNMENT", "No paired sequence blocks", score=best)
    query_start, query_end = query_ranges[0][0], query_ranges[-1][1]
    if strand == "-":
        query_start, query_end = len(query) - query_end, len(query) - query_start

    status = "UNIQUE_COMPLETE_QUERY" if paired == len(amplicon) else "UNIQUE_PARTIAL_QUERY"
    return IndividualAlignment(
        status, "", strand, tuple(blocks), (query_start, query_end),
        paired, exact, ambiguous, best,
    )


def run_individual_alignment(
    validation_run: Path,
    *,
    project_root: Path | None = None,
    output_dir: Path | None = None,
    compact: bool = False,
) -> dict[str, object]:
    """Audit existing predicted products against their own FASTA records.

    No design consensus, PAF, or new PCR prediction is used. The legacy
    mapping output stays unchanged. This report describes computational
    sequence consistency and must not be interpreted as sequencing success.

    Compact schema v2 stores the same product rows and BED blocks, plus the
    complete source record lengths and assay metadata in its JSON summary.
    The historical schema v1 remains the default during reader migration.
    """
    try:
        import Bio
        from Bio.Align import PairwiseAligner
    except ImportError as error:
        raise RuntimeError("Individual alignment requires Biopython from the project environment.") from error

    run_dir = validation_run.expanduser().resolve()
    root = (project_root or Path.cwd()).expanduser().resolve()
    output = (output_dir or run_dir / "tiled_individual_alignment").expanduser().resolve()
    if output.exists():
        raise FileExistsError(f"Individual alignment output exists: {output}. Choose a fresh --output-dir.")

    manifest_path = run_dir / "validation_manifest.json"
    manifest_hash = sha256_file(manifest_path)
    manifest, lengths, selected, fasta = _load_run(run_dir, root)
    if manifest.get("coverage_denominator_sequences", len(lengths)) != len(lengths):
        raise ValueError("Retained FASTA sequence count differs from validation manifest.")
    assays = _load_assays(run_dir, selected)
    products = _load_products(run_dir, assays, lengths)
    genomes = dict(read_fasta(fasta))
    if {key: len(seq) for key, seq in genomes.items()} != lengths:
        raise ValueError("Retained genome FASTA changed while being loaded.")
    sequences, product_fastas = _load_amplicon_sequences(run_dir, products, selected)
    source_files = [
        run_dir / "validation_manifest.json", fasta,
        run_dir / "inputs" / "assay_sequences" / "assay_metadata.tsv",
        *(run_dir / "mfeprimer" / scheme / "amplicons_all.tsv" for scheme in selected),
        *product_fastas,
    ]
    tm_file = run_dir / "mfeprimer" / "mfeprimer_tm_parameters.tsv"
    if tm_file.is_file():
        source_files.append(tm_file)
    source_hashes = {path: sha256_file(path) for path in source_files}
    if source_hashes[manifest_path] != manifest_hash:
        raise RuntimeError("Validation manifest changed while loading alignment inputs.")
    database = manifest["validation_database"]
    expected_digest = database.get("retained_fasta_permanent_sha256") or database.get("retained_sha256")
    if expected_digest is not None and source_hashes[fasta] != expected_digest:
        raise ValueError("Retained FASTA differs from validation manifest.")

    # Use a documented standard nucleotide similarity preset for this
    # computational audit. No assay-specific acceptance thresholds are applied.
    aligner = PairwiseAligner(scoring="blastn", mode="local")
    per_product: list[list[object]] = []
    bed_rows: list[list[object]] = []
    counters: dict[tuple[str, str], Counter] = defaultdict(Counter)
    coverage: dict[str, list[Interval]] = defaultdict(list)
    complete_coverage: dict[str, list[Interval]] = defaultdict(list)
    status_counts: Counter = Counter()
    comparisons: Counter = Counter()

    for product in products:
        query = sequences[(product.scheme, product.amp_id)]
        counts = counters[(product.hitid, product.scheme)]
        counts["predicted"] += 1
        if product.product_class != "TARGET":
            outcome = IndividualAlignment("NOT_EVALUATED", "Non-TARGET product")
        else:
            counts["target"] += 1
            if not (product.size_pass and product.eligible):
                outcome = IndividualAlignment("NOT_EVALUATED", "Excluded by original coverage selection")
            else:
                counts["eligible"] += 1
                outcome = _audit_individual_alignment(genomes[product.hitid], query, aligner)

        status_counts[outcome.status] += 1
        counts[outcome.status] += 1
        blocks = outcome.blocks
        span = (blocks[0][0], blocks[-1][1]) if blocks else None
        include = bool(blocks) and product.product_class == "TARGET" and product.size_pass and product.eligible
        comparison = (
            "NOT_ASSESSED" if span is None
            else "REPORTED_BINDING_UNVERIFIED" if product.binding_status != "VALIDATED" or product.binding is None
            else "SAME_OUTER_SPAN" if span == product.binding else "DIFFERENT_OUTER_SPAN"
        )
        comparisons[comparison] += 1
        if include:
            coverage[product.hitid].extend(blocks)
            if outcome.status == "UNIQUE_COMPLETE_QUERY":
                complete_coverage[product.hitid].extend(blocks)
            for index, (start, end) in enumerate(blocks, 1):
                bed_rows.append([
                    product.hitid, start, end,
                    f"{product.scheme}|Amp_{product.amp_id}|block_{index}",
                    0, outcome.strand,
                ])

        per_product.append([
            product.hitid, product.scheme, assays[product.scheme].pool, product.amp_id,
            product.product_class, "YES" if product.size_pass else "NO",
            "YES" if product.eligible else "NO", product.size, len(query),
            "YES" if len(query) == product.size else "NO",
            product.binding_status,
            product.binding[0] if product.binding else "",
            product.binding[1] if product.binding else "",
            outcome.status, outcome.note, outcome.strand,
            span[0] if span else "", span[1] if span else "",
            outcome.query_span[0] if outcome.query_span else "",
            outcome.query_span[1] if outcome.query_span else "",
            interval_bases(blocks) if blocks else "",
            outcome.query_bp if blocks else "",
            round(100 * outcome.query_bp / len(query), 4) if blocks else "",
            outcome.exact_matches if blocks else "",
            outcome.ambiguous_pairs if blocks else "",
            round(100 * outcome.exact_matches / outcome.query_bp, 4) if outcome.query_bp else "",
            outcome.score if outcome.score is not None else "",
            comparison, "YES" if include else "NO",
        ])

    genome_rows: list[list[object]] = []
    assay_rows: list[list[object]] = []
    matrix_rows: list[list[object]] = []
    gap_rows: list[list[object]] = []
    for hitid, length in lengths.items():
        merged = merge_intervals(coverage[hitid])
        covered = interval_bases(merged)
        complete = interval_bases(complete_coverage[hitid])
        if not 0 <= complete <= covered <= length:
            raise RuntimeError(f"Individual alignment coverage out of bounds: {hitid}")
        if compact:
            # These aggregate views are reproducible from the product rows,
            # local BED blocks and source record lengths, and need not be
            # materialized in the compact layout.
            continue
        states: list[str] = []
        total: Counter = Counter()
        for scheme in selected:
            c = counters[(hitid, scheme)]
            total.update(c)
            if c["UNIQUE_COMPLETE_QUERY"]:
                state = "UNIQUE_COMPLETE_QUERY"
            elif c["UNIQUE_PARTIAL_QUERY"]:
                state = "UNIQUE_PARTIAL_QUERY"
            elif c["AMBIGUOUS_ALIGNMENT"]:
                state = "AMBIGUOUS_ALIGNMENT"
            elif c["eligible"]:
                state = "NO_ALIGNMENT"
            elif c["target"]:
                state = "NO_ELIGIBLE_TARGET"
            else:
                state = "NO_PREDICTED_TARGET"
            states.append(state)
            assay_rows.append([
                hitid, scheme, assays[scheme].pool, c["predicted"], c["target"],
                c["eligible"], c["UNIQUE_COMPLETE_QUERY"], c["UNIQUE_PARTIAL_QUERY"],
                c["AMBIGUOUS_ALIGNMENT"], c["NO_ALIGNMENT"], state,
            ])
        genome_rows.append([
            hitid, length, total["predicted"], total["target"], total["eligible"],
            total["UNIQUE_COMPLETE_QUERY"], total["UNIQUE_PARTIAL_QUERY"],
            total["AMBIGUOUS_ALIGNMENT"], total["NO_ALIGNMENT"],
            covered, round(100 * covered / length, 4),
            complete, round(100 * complete / length, 4),
        ])
        matrix_rows.append([hitid, *states])
        for start, end in complement(merged, length):
            gap_rows.append([hitid, start, end, "NOT_COVERED_BY_UNIQUE_ALIGNMENTS"])

    filenames = {
        "product_alignments": "individual_alignments.tsv",
        "genome_coverage": "individual_genome_coverage.tsv",
        "assay_summary": "individual_assay_summary.tsv",
        "assay_matrix": "individual_assay_matrix.tsv",
        "mapping_bed": "individual_mapping.bed",
        "uncovered_regions": "individual_uncovered_regions.tsv",
        "summary": "individual_alignment_summary.json",
    }
    if compact:
        filenames = {
            key: name for key, name in filenames.items()
            if key in {"product_alignments", "mapping_bed", "summary"}
        }
    if any(sha256_file(path) != digest for path, digest in source_hashes.items()):
        raise RuntimeError("Individual alignment input changed during processing; no report published.")
    summary = {
        "schema_version": 2 if compact else 1,
        "stage": "tiled_individual_alignment",
        "selected_assays": selected,
        "validation_sequences": len(lengths),
        "predicted_products": len(products),
        "genome_assay_combinations": len(lengths) * len(selected),
        "reference_consensus_used": False,
        "alignment_engine": {"name": "Biopython PairwiseAligner", "version": Bio.__version__,
                             "mode": "local", "scoring_preset": "blastn"},
        "alignment_status_counts": dict(status_counts),
        "reported_outer_span_comparison_counts": dict(comparisons),
        "source_sha256": {portable_project_path(path): digest for path, digest in source_hashes.items()},
        "outputs": {key: portable_project_path(output / name) for key, name in filenames.items()},
        "limitations": [
            "This is a consistency audit of existing MFEprimer predicted products.",
            "Each eligible TARGET query is aligned only to its recorded source HitID.",
            "Alternative optimal alignments are not assigned arbitrary coordinates.",
            "Alignment blocks are zero-based half-open positions in the source FASTA.",
            "Unique aligned breadth includes partial queries; complete-query breadth is reported separately.",
            "Breadth is relative to the supplied FASTA record length, not inferred full-genome length.",
            "An alignment block can include mismatches or ambiguous letters; exact ACGT matches are reported separately.",
            "Uncovered intervals are not evidence of biological dropout.",
            "Equal outer spans alone are not proof of identical alignments.",
            "Regions are not independent sequencing observations or experimental PCR confirmation.",
        ],
    }

    if compact:
        # Retain all source IDs, including those with no predicted products.
        # No sequence bytes or duplicate per-genome/assay statistics are saved.
        summary.update({
            "artifact_layout": "compact",
            "genome_lengths": lengths,
            "assay_pools": {scheme: assays[scheme].pool for scheme in selected},
            "derived_tables": "RECONSTRUCT_FROM_PRODUCT_ROWS_AND_BED",
        })

    # Stage files in a temporary sibling directory so a failing write cannot
    # leave a seemingly completed result. Never overwrite an existing report.
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".tiled_individual_", dir=output.parent) as tmp:
        stage = Path(tmp)
        _save_tsv(stage / filenames["product_alignments"], _INDIVIDUAL_COLUMNS, per_product)
        if not compact:
            _save_tsv(stage / filenames["genome_coverage"], [
                "HitID", "SequenceLengthBp", "PredictedProducts", "TargetProducts", "EligibleTargets",
                "UniqueCompleteQueries", "UniquePartialQueries", "AmbiguousAlignments", "NoAlignments",
                "UniqueAlignedTargetBp", "UniqueAlignedTargetBreadthPercent",
                "CompleteQueryAlignedTargetBp", "CompleteQueryAlignedTargetBreadthPercent",
            ], genome_rows)
            _save_tsv(stage / filenames["assay_summary"], [
                "HitID", "Scheme", "Pool", "PredictedProducts", "TargetProducts", "EligibleTargets",
                "UniqueCompleteQueries", "UniquePartialQueries", "AmbiguousAlignments",
                "NoAlignments", "IndividualAlignmentStatus",
            ], assay_rows)
            _save_tsv(stage / filenames["assay_matrix"], ["HitID", *selected], matrix_rows)
            _save_tsv(stage / filenames["uncovered_regions"], [
                "HitID", "Start0", "End0", "Interpretation",
            ], gap_rows)
        with (stage / filenames["mapping_bed"]).open("w", encoding="utf-8", newline="") as handle:
            csv.writer(handle, delimiter="\t").writerows(bed_rows)
        if compact:
            summary["output_sha256"] = {
                name: sha256_file(stage / name)
                for key, name in filenames.items() if key != "summary"
            }
        (stage / filenames["summary"]).write_text(
            json.dumps(summary, indent=2) + "\n", encoding="utf-8",
        )
        if output.exists():
            raise FileExistsError(f"Individual alignment output already exists: {output}")
        stage.rename(output)

    print(f"TILED individual alignment: {len(lengths)} sequences, {len(selected)} assays, {len(products)} products")
    print("Design consensus: NOT USED")
    if compact:
        print("Output layout: COMPACT (product TSV, BED, provenance JSON)")
    if not sum(count for state, count in status_counts.items() if state != "NOT_EVALUATED"):
        print("Mapping assessment: NO ELIGIBLE TARGET PRODUCTS")
    for status, count in sorted(status_counts.items()):
        print(f"{status}: {count}")
    print(f"Output: {output}")
    return {key: output / name for key, name in filenames.items()}


def main(argv: list[str] | None = None) -> int:
    """Standalone entry point: python -m pcr_workflow.validation.tiled_mapping."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--validation-run", required=True, type=Path,
                        help="Completed results/<project>/validation/<run_id> directory")
    parser.add_argument("--project-root", type=Path, default=Path.cwd(),
                        help="Repository root for relative manifest paths (default: cwd)")
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument("--reference-fasta", type=Path, default=None,
                        help="Design reference; defaults to VarVAMP ambiguous_consensus.fasta")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--align", action="store_true",
                       help="Generate reference_alignment.paf with minimap2 (requires installation)")
    group.add_argument("--paf", type=Path, default=None,
                       help="Existing minimap2 -c PAF, validation query vs design reference")
    group.add_argument("--individual-align", action="store_true",
                       help="Audit each existing eligible product against its own source FASTA; no consensus used")
    parser.add_argument(
        "--compact", action="store_true",
        help="Write the compact individual layout (requires a compact-aware reader).",
    )
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--min-mapq", type=int, default=0)
    parser.add_argument("--min-region-fraction", type=float, default=0.95)
    parser.add_argument("--min-locus-fraction", type=float, default=0.80)
    args = parser.parse_args(argv)
    if args.compact and not args.individual_align:
        parser.error("--compact requires --individual-align")
    try:
        if args.individual_align:
            if args.reference_fasta is not None:
                raise ValueError("--individual-align does not use --reference-fasta.")
            run_individual_alignment(
                args.validation_run, project_root=args.project_root,
                output_dir=args.output_dir, compact=args.compact,
            )
        else:
            run_tiled_mapping(
                args.validation_run, project_root=args.project_root,
                output_dir=args.output_dir, reference_fasta=args.reference_fasta,
                paf_file=args.paf, align=args.align, threads=args.threads,
                min_mapq=args.min_mapq,
                min_region_fraction=args.min_region_fraction,
                min_locus_fraction=args.min_locus_fraction,
            )
    except (OSError, ValueError, RuntimeError, KeyError, json.JSONDecodeError) as error:
        parser.exit(1, f"ERROR: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
