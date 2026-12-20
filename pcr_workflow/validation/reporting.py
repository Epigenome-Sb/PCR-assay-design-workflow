# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aymane Faham
"""Run MFEprimer validation batches and save mode-specific comparison summaries.

SINGLE/TILED: report per-assay PCR products and their distance from the
varVAMP design size. This does not establish locus-specific amplification.
QPCR: optionally check original varVAMP probes on retained PCR products.
TILED multiplex QC and genomic breadth require separate implementations.
"""

from __future__ import annotations

import csv
import shutil
from math import isfinite
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

from . import run_management as _run_management
from .mfeprimer import analyse_and_extract_mfeprimer_amplicons
from .mfeprimer_qc import (
    inspect_mfeprimer_products,
    parse_mfeprimer_secondary_structures,
    print_compact_primer_table,
    print_general_potential_amplicon_statistics,
    print_potential_amplicons_by_pair,
    print_secondary_structure_qc,
    save_secondary_structure_qc,
)
from .probe_analysis import analyse_probe_with_blast
from .probe_variants import print_probe_variant_amplicon_table
from .questions import ask_yes_no
from .run_management import (
    compact_path,
    optional_portable_project_path,
    portable_project_path,
    progress,
    run_command,
)


# Keep the original coverage_results.tsv schema and column order, so older
# analysis scripts continue to work. New varVAMP checks go into separate TSVs.
_COVERAGE_COLUMNS = [
    "mode", "scheme", "potential_amplicons", "target_products",
    "self_priming_products", "valid_target_amplicons",
    "unique_positive_hitids", "primer_pair_coverage_percent",
    "probe_blast_total_valid_amplicons",
    "probe_blast_exact_0_mismatch_amplicons",
    "probe_blast_full_length_amplicons",
    "probe_blast_1_mismatch_amplicons",
    "probe_blast_2_mismatch_amplicons",
    "probe_blast_ge3_mismatch_amplicons",
    "probe_blast_0_mismatch_hitids",
    "probe_blast_1_mismatch_hitids",
    "probe_blast_2_mismatch_hitids",
    "probe_blast_ge3_mismatch_hitids",
    "probe_blast_partial_only_hitids",
    "probe_blast_no_hit_hitids",
    "probe_blast_full_length_ungapped_hitids",
    "valid_amplicons_fasta", "positive_hitids_file", "coverage_summary",
    "probe_blast_hitid_summary", "probe_blast_summary",
    "probe_blast_visual_alignment_by_hitid", "probe_blast_mismatch_positions",
    "qpcr_exact_global_percent", "qpcr_le1_mismatch_global_percent",
    "qpcr_le2_mismatch_global_percent", "qpcr_full_probe_site_global_percent",
    "probe_variant_statistics", "probe_variant_hitid_matrix",
]

_EXPECTED_SIZE_COLUMNS = [
    "scheme", "AmpID", "HitID", "Primer1", "Primer2", "ProductClass",
    "ObservedSizeBp", "VarVAMPExpectedSizeBp", "SizeDeltaBp",
    "AbsoluteSizeDeltaBp", "AbsoluteSizeDeltaPercent",
    "GlobalSizeFilterPass", "SelectedForLegacyCoverage",
    "BindingStatus", "BindingStart1", "BindingEnd1",
    "DesignReferenceStart1", "DesignReferenceEnd1",
    "DesignPool", "DesignLeftMeanTmC", "DesignRightMeanTmC",
    "GenomicLocusVerified",
    "WithinAutomaticSizeMargin",
    "AutomaticSizeMarginMinBp",
    "AutomaticSizeMarginMaxBp",
]

_TM_PARAMETER_COLUMNS = [
    "scheme", "mode", "varvamp_left_mean_tm_c",
    "varvamp_right_mean_tm_c", "varvamp_pair_mean_tm_c",
    "tm_margin_c", "effective_mfeprimer_tm_cutoff_c",
    "min_size_bp", "max_size_bp", "expected_amplicon_size_bp",
    "size_margin_percent", "size_margin_min_bp", "size_margin_max_bp",
    "size_reference_source",
]



def empty_probe_analysis() -> dict[str, object]:
    """Return the historical empty qPCR result schema."""
    return {
        "amplicon_total": 0,
        "amplicon_exact_0": 0,
        "amplicon_full_length": 0,
        "amplicon_1_mismatch": 0,
        "amplicon_2_mismatch": 0,
        "amplicon_ge3_mismatch": 0,
        "exact_0": 0,
        "mismatch_1": 0,
        "mismatch_2": 0,
        "mismatch_ge3": 0,
        "partial_only": 0,
        "no_hit": 0,
        "full_length_hitids": 0,
        "pcr_positive_hitids": 0,
        "hitid_summary": "",
        "blast_summary": "",
        "alignment_hitid_file": "",
        "mismatch_positions_file": "",
        "variant_statistics_file": "",
        "variant_hitid_matrix_file": "",
    }


def _write_tsv(path: Path, columns: list[str], rows: list[list[object]]) -> None:
    """Create a deterministic TSV and keep its header when no rows exist."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(columns)
        for row in rows:
            if len(row) != len(columns):
                raise RuntimeError(
                    f"Internal TSV schema mismatch for {path.name}: "
                    f"{len(row)} values for {len(columns)} columns."
                )
            writer.writerow(row)


def _read_varvamp_metadata(
    assay_inputs_dir: Path,
    assay_mode: str,
    selected_schemes: list[str],
) -> dict[str, dict[str, object]]:
    """Use the varVAMP metadata sidecar without changing the public runner API.

    Reference coordinates from varVAMP refer to its DESIGN reference, not
    directly to coordinates on each independently validated genome.
    """
    if assay_mode not in {"single", "tiled"}:
        return {}
    file = assay_inputs_dir / "assay_metadata.tsv"
    if not file.is_file():
        print("Design metadata: not available; expected-size comparison skipped.")
        return {}

    metadata: dict[str, dict[str, object]] = {}
    required = {
        "scheme", "amplicon_length", "pool", "reference_start", "reference_end",
        "forward_mean_tm", "reverse_mean_tm",
    }
    with file.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not required.issubset(reader.fieldnames or []):
            missing = sorted(required - set(reader.fieldnames or []))
            raise ValueError(
                f"Invalid varVAMP assay metadata {file}: missing {', '.join(missing)}."
            )
        for row in reader:
            scheme = str(row["scheme"] or "").strip()
            if not scheme or scheme in metadata:
                raise ValueError(f"Empty/duplicate scheme in {file}: {scheme!r}.")
            try:
                expected_length = int(row["amplicon_length"] or "")
                start = int(row["reference_start"] or "")
                end = int(row["reference_end"] or "")
                tm_left = (
                    float(row["forward_mean_tm"])
                    if str(row["forward_mean_tm"] or "").strip() else None
                )
                tm_right = (
                    float(row["reverse_mean_tm"])
                    if str(row["reverse_mean_tm"] or "").strip() else None
                )
            except (TypeError, ValueError) as error:
                raise ValueError(
                    f"Invalid numeric varVAMP metadata for {scheme} in {file}."
                ) from error
            if expected_length <= 0 or start <= 0 or end < start:
                raise ValueError(f"Invalid varVAMP length/coordinates for {scheme}.")
            if end - start + 1 != expected_length:
                raise ValueError(
                    f"Reference coordinates and design size disagree for {scheme}."
                )
            metadata[scheme] = {
                "amplicon_length": expected_length,
                "pool": str(row["pool"] or ""),
                "reference_start": start,
                "reference_end": end,
                "forward_mean_tm": tm_left,
                "reverse_mean_tm": tm_right,
            }

    missing = set(selected_schemes) - metadata.keys()
    if missing:
        raise ValueError(
            "Missing varVAMP metadata for selected assay(s): "
            + ", ".join(sorted(missing))
        )
    return {scheme: metadata[scheme] for scheme in selected_schemes}


def _write_expected_size_checks(
    metadata: dict[str, dict[str, object]],
    analyses: dict[str, dict[str, object]],
    selected_schemes: list[str],
    coverage_results_dir: Path,
    parameters: dict[str, object] | None = None,
) -> Path | None:
    """Compare every predicted product size to its varVAMP design size.

    These are descriptive comparisons, NOT an acceptance filter or evidence
    of correct genomic locus. They cannot replace genome-specific mapping.
    """
    # In QPCR automatic mode, reference sizes/Tms come from the original
    # qpcr_design.tsv and qpcr_primers.tsv, through questions.py. In
    # SINGLE/TILED, check consistency with the existing metadata sidecar.
    if parameters and parameters.get("mode") == "varvamp_tm_size_per_assay":
        expected = parameters.get("expected_size_by_scheme")
        references = parameters.get("tm_reference_by_scheme")
        if not isinstance(expected, dict) or not isinstance(references, dict):
            raise ValueError("Missing automatic varVAMP size/Tm references.")
        for scheme in selected_schemes:
            design_size = int(expected[scheme])
            tm_pair = references[scheme]
            if not isinstance(tm_pair, dict):
                raise ValueError(f"Invalid primer Tm metadata for {scheme}.")
            if scheme in metadata:
                if int(metadata[scheme]["amplicon_length"]) != design_size:
                    raise ValueError(
                        f"Conflicting varVAMP expected sizes for {scheme}: "
                        f"{metadata[scheme]['amplicon_length']} and {design_size}."
                    )
            else:
                metadata[scheme] = {
                    "amplicon_length": design_size,
                    "pool": "", "reference_start": "", "reference_end": "",
                    "forward_mean_tm": float(tm_pair["LEFT"]),
                    "reverse_mean_tm": float(tm_pair["RIGHT"]),
                }
    if not metadata:
        return None
    tolerances = (
        parameters.get("size_tolerance_by_scheme", {}) if parameters else {}
    )
    if not isinstance(tolerances, dict):
        raise ValueError("Invalid automatic size tolerance metadata.")
    summary_rows: list[list[object]] = []
    print("\nOriginal varVAMP design-size comparisons")
    print("----------------------------------------")
    print(
        f"{'Scheme':<16} {'Expected':>9} {'TARGET':>8} "
        f"{'Observed TARGET size(s)':>27}"
    )
    for scheme in selected_schemes:
        meta = metadata[scheme]
        design_size = int(meta["amplicon_length"])
        if "all_rows" not in analyses[scheme]:
            raise RuntimeError(
                f"{scheme}: updated mfeprimer.py is required for "
                "unfiltered varVAMP design-size comparisons."
            )
        product_rows = analyses[scheme]["all_rows"]
        # Never fall back to valid_rows, because it would hide off-target
        # and size-filtered products from the design-size report.
        if not isinstance(product_rows, list):
            raise RuntimeError(f"Invalid all_rows for {scheme}.")
        target_rows = [
            row for row in product_rows
            if row["ProductClass"] == "TARGET"
        ]
        sizes = [int(row["Size"]) for row in target_rows]
        observed_range = f"{min(sizes)}-{max(sizes)} bp" if sizes else "NONE"
        delta_abs = [abs(size - design_size) for size in sizes]
        exact_count = sum(size == design_size for size in sizes)

        report_dir = coverage_results_dir / scheme
        report_dir.mkdir(parents=True, exist_ok=True)
        details_file = report_dir / "expected_size_products.tsv"
        band = tolerances.get(scheme)
        if band is not None and not isinstance(band, dict):
            raise ValueError(f"Invalid size band for {scheme}.")
        band_min = int(band["min"]) if band is not None else None
        band_max = int(band["max"]) if band is not None else None
        matched = 0
        matched_hitids: set[str] = set()
        details: list[list[object]] = []
        for row in product_rows:
            observed = int(row["Size"])
            delta = observed - design_size
            within = (
                band_min <= observed <= band_max
                if band_min is not None and band_max is not None else None
            )
            if within and row["ProductClass"] == "TARGET":
                matched += 1
                matched_hitids.add(str(row["HitID"]))
            details.append([
                scheme, row["AmpID"], row["HitID"],
                row["Primer1"], row["Primer2"], row["ProductClass"],
                observed, design_size, delta, abs(delta),
                round(100.0 * abs(delta) / design_size, 4),
                row["SizePass"], row["CoverageEligible"],
                row.get("BindingStatus", "NOT_REPORTED"),
                row.get("BindingStart1"), row.get("BindingEnd1"),
                meta["reference_start"], meta["reference_end"],
                meta["pool"], meta["forward_mean_tm"],
                meta["reverse_mean_tm"], "NOT_ASSESSED",
                "YES" if within else "NO" if within is not None else "NOT_SET",
                band_min if band_min is not None else "",
                band_max if band_max is not None else "",
            ])
        _write_tsv(details_file, _EXPECTED_SIZE_COLUMNS, details)
        summary_rows.append([
            scheme, design_size, meta["pool"],
            meta["reference_start"], meta["reference_end"],
            len(product_rows), len(sizes), len({str(r["HitID"]) for r in target_rows}),
            min(sizes) if sizes else "", max(sizes) if sizes else "",
            exact_count, min(delta_abs) if delta_abs else "", 
            portable_project_path(details_file),
            band_min if band_min is not None else "",
            band_max if band_max is not None else "",
            matched if band is not None else "",
            len(matched_hitids) if band is not None else "",
        ])
        print(f"{scheme:<16} {design_size:>9} {len(sizes):>8} {observed_range:>27}")
        if band is not None:
            print(
                f"  Expected-size band: {band_min}-{band_max} bp; "
                f"TARGET products in band: {matched}/{len(sizes)}; "
                f"unique HitIDs in band: {len(matched_hitids)}"
            )

    summary_file = coverage_results_dir / "expected_size_summary.tsv"
    _write_tsv(summary_file, [
        "scheme", "design_amplicon_length_bp", "design_pool",
        "design_reference_start_1based", "design_reference_end_1based",
        "potential_products", "role_target_products", "role_target_unique_hitids",
        "min_role_target_size_bp", "max_role_target_size_bp",
        "exact_design_size_products", "min_absolute_size_delta_bp", "details_tsv",
        "automatic_size_margin_min_bp", "automatic_size_margin_max_bp",
        "role_target_products_within_automatic_margin",
        "role_target_unique_hitids_within_automatic_margin",
    ], summary_rows)
    print(
        "Note: varVAMP reference coordinates and observed PCR product sizes "
        "are not evidence of the same genomic locus on every validation sequence."
    )
    return summary_file


def _coverage_manifest_row(
    assay_mode: str,
    scheme: str,
    analysis: dict[str, object],
    probe: dict[str, object],
    probe_enabled: bool,
    total_target_sequences: int,
) -> list[object]:
    """Build the exact legacy 34-column coverage record."""
    def global_pct(value: int) -> object:
        if assay_mode != "qpcr" or not probe_enabled:
            return ""
        return f"{(100.0 * value / total_target_sequences):.4f}"

    exact = int(probe["exact_0"])
    le1 = exact + int(probe["mismatch_1"])
    le2 = le1 + int(probe["mismatch_2"])
    return [
        assay_mode, scheme,
        analysis["potential_amplicons"], analysis["target_products"],
        analysis["self_priming_products"], analysis["valid_target_amplicons"],
        analysis["unique_positive_hitids"], f"{analysis['coverage_pct']:.4f}",
        probe["amplicon_total"], probe["amplicon_exact_0"],
        probe["amplicon_full_length"], probe["amplicon_1_mismatch"],
        probe["amplicon_2_mismatch"], probe["amplicon_ge3_mismatch"],
        exact, probe["mismatch_1"], probe["mismatch_2"],
        probe["mismatch_ge3"], probe["partial_only"], probe["no_hit"],
        probe["full_length_hitids"],
        portable_project_path(Path(analysis["valid_fasta"])),
        portable_project_path(Path(analysis["positive_hitids"])),
        portable_project_path(Path(analysis["summary"])),
        optional_portable_project_path(probe["hitid_summary"]),
        optional_portable_project_path(probe["blast_summary"]),
        optional_portable_project_path(probe["alignment_hitid_file"]),
        optional_portable_project_path(probe["mismatch_positions_file"]),
        global_pct(exact), global_pct(le1), global_pct(le2),
        global_pct(int(probe["full_length_hitids"])),
        optional_portable_project_path(probe["variant_statistics_file"]),
        optional_portable_project_path(probe["variant_hitid_matrix_file"]),
    ]


def _resolve_mfeprimer_settings(
    parameters: dict[str, object] | None,
    selected_schemes: list[str],
) -> tuple[dict[str, tuple[int, int, float] | None], list[list[object]]]:
    """Resolve validated -s/-S/-t for EACH assay before any MFEprimer run.

    A None setting means genuine MFEprimer defaults: no command-line search
    flags are added. Automatic modes always use separate per-assay flags.
    """
    settings: dict[str, tuple[int, int, float] | None] = {}
    rows: list[list[object]] = []
    if parameters is None:
        for scheme in selected_schemes:
            settings[scheme] = None
            rows.append([
                scheme, "defaults", "", "", "", "", 30,
                0, 2000, "", "", "", "", "",
            ])
        return settings, rows

    if not isinstance(parameters, dict):
        raise ValueError("MFEprimer parameters must be a dictionary or None.")
    mode = str(parameters.get("mode") or "custom")
    if mode not in {
        "custom", "varvamp_informed", "varvamp_tm_per_assay",
        "varvamp_tm_size_per_assay",
    }:
        raise ValueError(f"Unsupported MFEprimer parameter mode: {mode}.")

    automatic = mode in {"varvamp_tm_per_assay", "varvamp_tm_size_per_assay"}
    new_automatic = mode == "varvamp_tm_size_per_assay"
    if automatic:
        cutoffs = parameters.get("tm_cutoff_by_scheme")
        references = parameters.get("tm_reference_by_scheme")
        if not isinstance(cutoffs, dict) or not isinstance(references, dict):
            raise ValueError("Automatic mode requires per-assay Tm values.")
        try:
            margin = float(parameters["tm_margin"])
        except (KeyError, TypeError, ValueError) as error:
            raise ValueError("Missing/invalid automatic Tm margin.") from error
        if not isfinite(margin) or not 0 <= margin <= 30:
            raise ValueError("Invalid automatic Tm margin.")
        if new_automatic:
            expected_sizes = parameters.get("expected_size_by_scheme")
            size_sources = parameters.get("size_reference_by_scheme")
            size_bands = parameters.get("size_tolerance_by_scheme")
            min_sizes = parameters.get("min_size_by_scheme")
            max_sizes = parameters.get("max_size_by_scheme")
            try:
                size_margin = float(parameters["size_margin_percent"])
            except (KeyError, TypeError, ValueError) as error:
                raise ValueError("Missing/invalid automatic size margin.") from error
            if not all(isinstance(item, dict) for item in (
                expected_sizes, size_sources, size_bands, min_sizes, max_sizes,
            )):
                raise ValueError("Automatic mode requires per-assay size metadata.")
            if not isfinite(size_margin) or not 0 <= size_margin <= 200:
                raise ValueError("Invalid automatic size margin.")

    for scheme in selected_schemes:
        left = right = pair_mean = expected = band_min = band_max = ""
        size_source = size_margin_value = margin_value = ""
        if automatic:
            try:
                reference = references[scheme]
                left = float(reference["LEFT"])
                right = float(reference["RIGHT"])
                cutoff = float(cutoffs[scheme])
            except (TypeError, KeyError, ValueError, IndexError) as error:
                raise ValueError(
                    f"Missing or invalid automatic Tm for {scheme}."
                ) from error
            if not all(isfinite(value) and 0 < value < 100
                       for value in (left, right)):
                raise ValueError(f"Invalid varVAMP primer Tm for {scheme}.")
            pair_mean = round((left + right) / 2.0, 2)
            margin_value = margin
            if new_automatic:
                try:
                    min_size = int(min_sizes[scheme])
                    max_size = int(max_sizes[scheme])
                    expected = int(expected_sizes[scheme])
                    band = size_bands[scheme]
                    band_min = int(band["min"])
                    band_max = int(band["max"])
                    size_source = str(size_sources[scheme])
                except (TypeError, KeyError, ValueError) as error:
                    raise ValueError(
                        f"Missing or invalid automatic Size for {scheme}."
                    ) from error
                if not (1 <= expected <= 100000 and
                        0 <= band_min <= band_max and
                        band_min <= expected <= band_max and
                        0 <= min_size <= expected <= max_size):
                    raise ValueError(f"Invalid per-assay Size range for {scheme}.")
                size_margin_value = size_margin
            else:
                min_size = int(parameters["min_size"])
                max_size = int(parameters["max_size"])
        else:
            try:
                cutoff = float(parameters["tm_cutoff"])
                min_size = int(parameters["min_size"])
                max_size = int(parameters["max_size"])
            except (KeyError, TypeError, ValueError) as error:
                raise ValueError("Invalid custom MFEprimer parameters.") from error

        if not isfinite(cutoff) or not 0 <= cutoff <= 100:
            raise ValueError(f"Invalid MFEprimer Tm cutoff for {scheme}: {cutoff}.")
        if not 0 <= min_size <= max_size <= 100000:
            raise ValueError(
                f"Invalid MFEprimer size search range for {scheme}: "
                f"{min_size}-{max_size}."
            )
        settings[scheme] = (min_size, max_size, cutoff)
        rows.append([
            scheme, mode, left, right, pair_mean, margin_value, cutoff,
            min_size, max_size, expected, size_margin_value,
            band_min, band_max, size_source,
        ])

    return settings, rows


def run_mfeprimer_pairs(
    schemes: dict[str, dict[str, str]],
    selected_schemes: list[str],
    assay_inputs_dir: Path,
    mfeprimer_results_dir: Path,
    probe_results_dir: Path,
    summary_results_dir: Path,
    database: Path,
    parameters: dict[str, object] | None,
    total_target_sequences: int,
    min_target_size: int | None,
    max_target_size: int | None,
    assay_mode: str,
    threads: int,
) -> dict[str, object]:
    """Run individual MFEprimer full QC, optional QPCR BLAST, and summaries.

    All legacy positional parameters and output names remain compatible with
    workflow.py/run_management.py. No TILED multiplex or breadth is implied.
    """
    if assay_mode not in {"single", "qpcr", "tiled"}:
        raise ValueError(f"Unknown assay mode {assay_mode!r}.")
    if not selected_schemes:
        raise ValueError("Select at least one VarVAMP assay.")
    if len(selected_schemes) != len(set(selected_schemes)):
        raise ValueError("The selected assay list contains duplicates.")
    if total_target_sequences <= 0:
        raise ValueError("The validation database must contain at least one sequence.")
    if threads < 1:
        raise ValueError("Thread count must be positive.")
    if (min_target_size is None) != (max_target_size is None):
        raise ValueError("Provide both post-search size bounds or neither.")
    if min_target_size is not None and not (
        0 <= min_target_size <= max_target_size <= 100000
    ):
        raise ValueError("Invalid post-search target-amplicon size bounds.")
    for scheme in selected_schemes:
        if scheme not in schemes:
            raise ValueError(f"Unknown selected assay: {scheme}.")
        expected_roles = {"LEFT", "RIGHT"}
        if not expected_roles.issubset(schemes[scheme]):
            raise ValueError(f"Assay {scheme} has no complete primer pair.")
        if assay_mode == "qpcr" and "PROBE" not in schemes[scheme]:
            raise ValueError(f"QPCR assay {scheme} has no probe.")

    # Keep legacy directory semantics: the summary argument remains unused,
    # and permanent PCR coverage tables live under sibling coverage/.
    coverage_results_dir = summary_results_dir.parent / "coverage"
    for directory in (mfeprimer_results_dir, coverage_results_dir):
        directory.mkdir(parents=True, exist_ok=True)

    metadata = _read_varvamp_metadata(
        assay_inputs_dir, assay_mode, selected_schemes
    )

    # Fail before launching MFEprimer if ANY selected assay lacks complete
    # automatic settings. This also protects a one-assay selection and ALL.
    search_settings, tm_parameter_rows = _resolve_mfeprimer_settings(
        parameters, selected_schemes
    )
    if parameters and parameters.get("mode") == "varvamp_tm_size_per_assay":
        expected_sizes = parameters["expected_size_by_scheme"]
        for scheme in selected_schemes:
            if scheme in metadata and (
                int(metadata[scheme]["amplicon_length"])
                != int(expected_sizes[scheme])
            ):
                raise ValueError(
                    f"Conflicting varVAMP expected sizes for {scheme}: "
                    "the sidecar and selected automatic settings differ."
                )

    run_manifest: list[list[object]] = []
    reports: dict[str, Path] = {}
    scheme_dirs: dict[str, Path] = {}
    previews: dict[str, dict[str, object]] = {}
    secondary_by_scheme: dict[str, dict[str, object]] = {}

    print("\n8. Primer-pair validation")
    print("=========================")
    print(f"Database : {compact_path(database)} (N={total_target_sequences})")
    print(f"Assays   : {len(selected_schemes)}")

    mfeprimer_tm_file = mfeprimer_results_dir / "mfeprimer_tm_parameters.tsv"
    _write_tsv(mfeprimer_tm_file, _TM_PARAMETER_COLUMNS, tm_parameter_rows)
    if parameters and parameters.get("mode") == "varvamp_tm_size_per_assay":
        print("Search filters: per-assay varVAMP Tm and broad size bounds")
        print("Size tolerance: post-search annotation; no product removal")

    # Phase A: raw specificity and secondary-structure QC for each pair.
    # Retain an intentionally broad MFEprimer search. Post-search design-size
    # comparison must not hide unexpected products or alter the raw reports.
    for scheme in selected_schemes:
        pair_file = assay_inputs_dir / "primer_pairs" / f"{scheme}_primers.fasta"
        if not pair_file.is_file():
            raise FileNotFoundError(f"MFEprimer primer FASTA missing: {pair_file}")
        scheme_dir = mfeprimer_results_dir / scheme
        scheme_dir.mkdir(parents=True, exist_ok=True)
        scheme_dirs[scheme] = scheme_dir
        output_prefix = scheme_dir / scheme
        command = [
            "mfeprimer", "-i", str(pair_file),
            "-d", str(database), "-o", str(output_prefix),
        ]
        flags = search_settings[scheme]
        if flags is not None:
            min_size, max_size, cutoff = flags
            command.extend([
                "-s", str(min_size), "-S", str(max_size), "-t", str(cutoff),
            ])

        progress(f"MFEprimer full QC {scheme}", "RUN")
        run_command(command)

        # MFEprimer full-QC legacy report is required for hairpin/dimer QC and
        # exact PCR-product sequence extraction; a .spec.tsv alone is insufficient.
        legacy_report = output_prefix
        spec_tsv = Path(str(output_prefix) + ".spec.tsv")
        if not legacy_report.is_file():
            if spec_tsv.is_file():
                raise RuntimeError(
                    f"MFEprimer wrote {spec_tsv}, but the workflow requires "
                    "its full legacy text report to extract products and QC."
                )
            raise RuntimeError(
                f"MFEprimer completed without a recognized report for {scheme}."
            )

        reports[scheme] = legacy_report
        previews[scheme] = inspect_mfeprimer_products(legacy_report, scheme)
        secondary_qc = parse_mfeprimer_secondary_structures(legacy_report)
        secondary_by_scheme[scheme] = secondary_qc
        if (
            not secondary_qc["hairpin_section_found"]
            or not secondary_qc["dimer_section_found"]
        ):
            raise RuntimeError(
                f"Incomplete MFEprimer full QC for {scheme}: Hairpin List "
                f"and/or Dimer List not found in {legacy_report}."
            )

        run_manifest.append([
            scheme, portable_project_path(pair_file),
            portable_project_path(database), portable_project_path(legacy_report),
        ])
        progress(f"MFEprimer full QC {scheme}", "OK")

    for scheme in selected_schemes:
        print_compact_primer_table(reports[scheme], scheme)
        print(
            "Potential amplicons reported by MFEprimer: "
            f"{int(previews[scheme]['potential'])}"
        )

    print_secondary_structure_qc(
        secondary_by_scheme, selected_schemes, assay_mode
    )
    qc_dir = mfeprimer_results_dir / "quality_control"
    secondary_summary_file, secondary_details_file = save_secondary_structure_qc(
        qc_dir, secondary_by_scheme, selected_schemes
    )
    print_general_potential_amplicon_statistics(
        previews, selected_schemes, total_target_sequences
    )
    print_potential_amplicons_by_pair(previews, selected_schemes)

    print("\nFilter decision")
    print("---------------")
    print(
        "The downstream selected-class coverage can use TARGET only or "
        "TARGET + SELF_PRIMING. Other products remain available in raw reports."
    )
    print("TARGET       : LEFT×RIGHT / RIGHT×LEFT of the selected scheme")
    print("SELF_PRIMING : LEFT×LEFT / RIGHT×RIGHT")
    print("CROSS_SCHEME / OTHER: never counted as selected-assay coverage")
    exclude_self_priming = ask_yes_no(
        "Apply the TARGET-only filter before coverage and probe analysis?"
    )
    if not exclude_self_priming:
        print(
            "CAUTION: coverage of TARGET + SELF_PRIMING is an exploratory "
            "selected-class metric, not strict assay recovery."
        )

    # Phase B: classify and extract all products, keeping legacy output files.
    analyses: dict[str, dict[str, object]] = {}
    for scheme in selected_schemes:
        call_args = (
            reports[scheme], scheme, scheme_dirs[scheme],
            total_target_sequences, min_target_size, max_target_size,
        )
        if _run_management.VERBOSE:
            analysis = analyse_and_extract_mfeprimer_amplicons(
                *call_args, exclude_self_priming=exclude_self_priming
            )
        else:
            with redirect_stdout(StringIO()):
                analysis = analyse_and_extract_mfeprimer_amplicons(
                    *call_args, exclude_self_priming=exclude_self_priming
                )

        original_summary = Path(analysis["summary"])
        coverage_dir = coverage_results_dir / scheme
        coverage_dir.mkdir(parents=True, exist_ok=True)
        permanent_summary = coverage_dir / original_summary.name
        if permanent_summary.exists():
            raise RuntimeError(
                f"Coverage report already exists; refusing overwrite: {permanent_summary}"
            )
        shutil.move(str(original_summary), str(permanent_summary))
        analysis["summary"] = permanent_summary
        analyses[scheme] = analysis

    print("\nResults AFTER filtering")
    print("-----------------------")
    filter_label = (
        "TARGET only (SELF_PRIMING excluded)"
        if exclude_self_priming else "TARGET + SELF_PRIMING retained"
    )
    print(f"Filter applied: {filter_label}")
    print(
        f"\n{'Scheme':<16} {'Potential':>9} {'TARGET':>8} "
        f"{'SELF':>7} {'Retained':>9} {'Removed':>8} "
        f"{'PCR+':>7} {'Coverage':>10}"
    )
    print("-" * 84)

    retained_assays = 0
    for scheme in selected_schemes:
        preview, analysis = previews[scheme], analyses[scheme]
        potential = int(preview["potential"])
        target = int(preview["class_counts"].get("TARGET", 0))
        self_products = int(preview["class_counts"].get("SELF_PRIMING", 0))
        retained = int(analysis["valid_target_amplicons"])
        positive = int(analysis["unique_positive_hitids"])
        retained_assays += int(positive > 0)
        print(
            f"{scheme:<16} {potential:>9} {target:>8} "
            f"{self_products:>7} {retained:>9} {potential - retained:>8} "
            f"{positive:>7} {float(analysis['coverage_pct']):>9.2f}%"
        )

    if len(selected_schemes) > 1:
        print(
            "\nAssays with >=1 selected-class PCR-positive HitID: "
            f"{retained_assays}/{len(selected_schemes)}"
        )
    else:
        scheme = selected_schemes[0]
        analysis = analyses[scheme]
        print(
            "\nRetained PCR-positive targets: "
            f"{analysis['unique_positive_hitids']}/{total_target_sequences} "
            f"({float(analysis['coverage_pct']):.2f} %)"
        )

    if _run_management.VERBOSE:
        print(f"Coverage set: {filter_label}")

    expected_size_file = _write_expected_size_checks(
        metadata, analyses, selected_schemes, coverage_results_dir, parameters
    )

    # Phase C: QPCR probe evaluation is optional and never runs for SINGLE/TILED.
    probe_results: dict[str, dict[str, object]] = {
        scheme: empty_probe_analysis() for scheme in selected_schemes
    }
    probe_validation_enabled = False
    if assay_mode == "qpcr":
        eligible = [
            scheme for scheme in selected_schemes
            if int(analyses[scheme]["valid_target_amplicons"]) > 0
        ]
        print("\n9. Probe validation")
        print("===================")
        if not eligible:
            print("No retained PCR amplicons; probe validation skipped.")
        else:
            probe_validation_enabled = ask_yes_no(
                "Test the existing VarVAMP probe(s) on the retained PCR products?"
            )
            if not probe_validation_enabled:
                print("Probe validation skipped by user.")

        if probe_validation_enabled:
            for scheme in eligible:
                progress(f"Probe BLAST {scheme}", "RUN")
                probe_scheme_dir = probe_results_dir / scheme
                probe_scheme_dir.mkdir(parents=True, exist_ok=True)
                call_args = (
                    scheme, schemes[scheme]["PROBE"],
                    Path(analyses[scheme]["valid_fasta"]),
                    list(analyses[scheme]["valid_rows"]),
                    probe_scheme_dir, total_target_sequences, threads,
                )
                if _run_management.VERBOSE:
                    blast_analysis = analyse_probe_with_blast(*call_args)
                else:
                    with redirect_stdout(StringIO()):
                        blast_analysis = analyse_probe_with_blast(*call_args)
                probe_results[scheme] = blast_analysis
                progress(f"Probe BLAST {scheme}", "OK")

            for scheme in eligible:
                print_probe_variant_amplicon_table(
                    scheme,
                    schemes[scheme]["PROBE"],
                    Path(probe_results[scheme]["variant_statistics_file"]),
                    int(analyses[scheme]["valid_target_amplicons"]),
                )

            print("\nBest probe result across all concrete variants")
            print("----------------------------------------------")
            print(
                f"{'Scheme':<16} {'PCR+':>6} {'Exact':>7} "
                f"{'<=1MM':>7} {'<=2MM':>7} {'Full-site':>10}"
            )
            print("-" * 58)
            probe_positive_assays = 0
            for scheme in selected_schemes:
                result = probe_results[scheme]
                positive = int(result["pcr_positive_hitids"])
                exact = int(result["exact_0"])
                le1 = exact + int(result["mismatch_1"])
                le2 = le1 + int(result["mismatch_2"])
                full = int(result["full_length_hitids"])
                probe_positive_assays += int(full > 0)
                print(
                    f"{scheme:<16} {positive:>6} {exact:>7} "
                    f"{le1:>7} {le2:>7} {full:>10}"
                )
            print(
                "\nThe probe columns count unique HitIDs; they do not "
                "double-count multiple amplicons from the same genome."
            )
            if len(selected_schemes) > 1:
                print(
                    "Assays with >=1 full-length probe site: "
                    f"{probe_positive_assays}/{len(selected_schemes)}"
                )
            if not exclude_self_priming:
                print(
                    "CAUTION: the selected PCR products include SELF_PRIMING; "
                    "these are not strict LEFT+RIGHT qPCR validation results."
                )

    # Phase D: preserve original coverage_results.tsv columns and return keys.
    coverage_rows = [
        _coverage_manifest_row(
            assay_mode, scheme, analyses[scheme], probe_results[scheme],
            probe_validation_enabled, total_target_sequences,
        )
        for scheme in selected_schemes
    ]

    final_step = 10 if assay_mode == "qpcr" else 9
    print(f"\n{final_step}. Final assay comparison")
    print("=" * len(f"{final_step}. Final assay comparison"))
    if assay_mode == "qpcr" and probe_validation_enabled:
        print(f"Denominator: complete validation database (N={total_target_sequences})")
        print(
            f"{'Scheme':<16} {'PCR':>8} {'Exact':>9} "
            f"{'<=1 MM':>9} {'<=2 MM':>9} {'Full-site':>10}"
        )
        print("-" * 64)
        for row in coverage_rows:
            print(
                f"{str(row[1]):<16} {float(row[7]):>7.2f}% "
                f"{float(row[28]):>8.2f}% {float(row[29]):>8.2f}% "
                f"{float(row[30]):>8.2f}% {float(row[31]):>8.2f}%"
            )
        print(
            "PCR = selected-class positive HitIDs. Probe columns require "
            "PCR positivity plus the stated probe alignment criterion."
        )
    else:
        print(f"{'Scheme':<20} {'PCR coverage':>14} {'PCR+ HitIDs':>12}")
        print("-" * 50)
        for row in coverage_rows:
            print(
                f"{str(row[1]):<20} {float(row[7]):>13.2f}% "
                f"{int(row[6]):>12d}"
            )
        if assay_mode == "qpcr":
            print("Probe columns were not calculated because validation was skipped.")

    if assay_mode == "tiled":
        print(
            "\nTILED status: individual assay QC only. Multiplex pool "
            "interactions and genome-wide breadth are NOT yet calculated."
        )
        if len(selected_schemes) < len(schemes):
            print(
                "TILED panel: PARTIAL selection; any later panel-level "
                "coverage must use only the selected assays."
            )

    mfeprimer_runs_file = mfeprimer_results_dir / "mfeprimer_runs.tsv"
    _write_tsv(
        mfeprimer_runs_file,
        ["scheme", "primer_pair_fasta", "target_database", "mfeprimer_result"],
        run_manifest,
    )
    coverage_manifest_file = coverage_results_dir / "coverage_results.tsv"
    _write_tsv(coverage_manifest_file, _COVERAGE_COLUMNS, coverage_rows)

    print("\nValidation completed")
    print("====================")
    print(f"Mode    : {assay_mode.upper()}")
    print(f"Results : {compact_path(coverage_results_dir.parent)}")
    print(f"Summary : {compact_path(coverage_manifest_file)}")
    if expected_size_file:
        print(f"Design-size checks: {compact_path(expected_size_file)}")
    print(f"Hairpin/dimer summary : {compact_path(secondary_summary_file)}")
    if secondary_details_file.is_file() and secondary_details_file.stat().st_size:
        print(f"Hairpin/dimer details : {compact_path(secondary_details_file)}")
    if _run_management.VALIDATION_LOG is not None:
        print(f"Log     : {compact_path(_run_management.VALIDATION_LOG)}")
    if not _run_management.VERBOSE:
        print("Details : saved to files; use --verbose for expanded terminal output.")

    return {
        "exclude_self_priming": exclude_self_priming,
        "probe_validation_enabled": probe_validation_enabled,
        "coverage_results": coverage_manifest_file,
        "mfeprimer_runs": mfeprimer_runs_file,
        "secondary_summary": secondary_summary_file,
        "secondary_details": secondary_details_file,
        "expected_size_results": expected_size_file,
        "mfeprimer_tm_parameters": mfeprimer_tm_file,
        "tiled_multiplex_executed": False,
        "tiled_genomic_breadth_executed": False,
    }
