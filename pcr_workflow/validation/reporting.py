# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aymane Faham
"""Run MFEprimer validation batches and save mode-specific comparison summaries.

SINGLE/TILED: report per-assay PCR products and their distance from the
varVAMP design size. This does not establish locus-specific amplification.
QPCR: optionally check original varVAMP probes on retained PCR products.
TILED: a separate read-only report summarizes completed individual alignments
from either the historical tables or the compact product TSV/BED/JSON layout.
Multiplex QC and experimental sequencing are not inferred from that report.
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
    Run the separate individual report only after the manifest and alignment
    artifacts have been written.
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
    analysis_label = (
        "coverage and probe analysis"
        if assay_mode == "qpcr"
        else "coverage analysis"
    )
    exclude_self_priming = ask_yes_no(
        f"Apply the TARGET-only filter before {analysis_label}?"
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
            show_probe_details = _run_management.VERBOSE or len(selected_schemes) == 1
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
                if show_probe_details:
                    blast_analysis = analyse_probe_with_blast(*call_args)
                else:
                    with redirect_stdout(StringIO()):
                        blast_analysis = analyse_probe_with_blast(*call_args)
                probe_results[scheme] = blast_analysis
                progress(f"Probe BLAST {scheme}", "OK")

            if show_probe_details:
                for scheme in eligible:
                    print_probe_variant_amplicon_table(
                        scheme,
                        schemes[scheme]["PROBE"],
                        Path(probe_results[scheme]["variant_statistics_file"]),
                        int(analyses[scheme]["valid_target_amplicons"]),
                    )
            else:
                print("Per-assay probe and variant details: saved in files; use --verbose for terminal display.")

            print("\nBest probe result across all concrete variants")
            print("----------------------------------------------")
            print(
                f"{'Scheme':<16} {'PCR+':>6} {'Exact':>7} "
                f"{'<=1MM':>7} {'<=2MM':>7} {'Full-site':>10}"
            )
            print("-" * 58)
            probe_positive_assays = 0
            for scheme in selected_schemes:
                if scheme not in eligible:
                    print(f"{scheme:<16} {0:>6} {'N/A':>7} {'N/A':>7} {'N/A':>7} {'N/A':>10}")
                    continue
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
            if len(eligible) < len(selected_schemes):
                print("N/A = no retained PCR products for probe assessment.")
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
        if len(eligible) < len(selected_schemes):
            print("Zero joint PCR/probe recovery for assays without retained products "
                  "does not mean their probes were independently assessed.")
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
            "\nTILED status: individual assay QC completed. Individual alignment "
            "and its reporting are separate post-validation stages. "
            "Multiplex pool interactions and sequencing-read breadth are not assessed here."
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


def build_tiled_pcr_recovery(
    genome_lengths: dict[str, int],
    selected: list[str],
    products_by_scheme: dict[str, list[dict[str, object]]],
) -> dict[str, object]:
    """Count existing TARGET products, independently of alignment outcome.

    Every selected assay must have a completed product table (an empty table
    is valid). All retained FASTA IDs are present, including zero-product IDs.
    """
    from collections import Counter

    if (not genome_lengths or any(not key or length <= 0 for key, length in genome_lengths.items())
            or not selected or len(set(selected)) != len(selected)
            or set(products_by_scheme) != set(selected)):
        raise ValueError("Incomplete genome or assay inputs for PCR recovery.")

    predicted = Counter()
    raw_targets = Counter()
    retained = Counter()
    for scheme in selected:
        seen: set[int] = set()
        for row in products_by_scheme[scheme]:
            hitid = str(row["HitID"])
            amp_id = int(row["AmpID"])
            product_class = row["ProductClass"]
            size_pass = row["SizePass"]
            eligible = row["CoverageEligible"]
            if (hitid not in genome_lengths or amp_id < 1 or amp_id in seen
                    or product_class not in {"TARGET", "SELF_PRIMING", "CROSS_SCHEME", "OTHER"}
                    or size_pass not in {"YES", "NO"} or eligible not in {"YES", "NO"}):
                raise ValueError(f"Invalid PCR product in {scheme}: Amp_{amp_id}, {hitid}")
            seen.add(amp_id)
            if (eligible == "YES" and (
                    size_pass != "YES" or product_class not in {"TARGET", "SELF_PRIMING"})):
                raise ValueError(f"Inconsistent product eligibility in {scheme}: Amp_{amp_id}")
            if product_class == "TARGET" and size_pass != eligible:
                raise ValueError(f"Inconsistent TARGET filtering in {scheme}: Amp_{amp_id}")
            key = (hitid, scheme)
            predicted[key] += 1
            raw_targets[key] += int(product_class == "TARGET")
            retained[key] += int(product_class == "TARGET" and eligible == "YES")

    genomes: dict[str, dict[str, object]] = {}
    profiles: Counter = Counter()
    distribution: Counter = Counter()
    n = len(genome_lengths)
    k = len(selected)
    for hitid, length in genome_lengths.items():
        counts = [retained[(hitid, scheme)] for scheme in selected]
        raw = sum(raw_targets[(hitid, scheme)] for scheme in selected)
        profile = "".join("V" if count else "X" for count in counts)
        positive = profile.count("V")
        profiles[profile] += 1
        distribution[positive] += 1
        genomes[hitid] = {
            "length_bp": length,
            "retained_by_assay": counts,
            "predicted_products": sum(predicted[(hitid, scheme)] for scheme in selected),
            "predicted_target_products": raw,
            "retained_target_products": sum(counts),
            "excluded_target_products": raw - sum(counts),
            "positive_assays": positive,
            "multiple_product_assays": sum(count > 1 for count in counts),
            "profile": profile,
        }

    per_assay = []
    for scheme in selected:
        keys = [(hitid, scheme) for hitid in genome_lengths]
        positive = sum(retained[key] > 0 for key in keys)
        per_assay.append({
            "scheme": scheme,
            "predicted_products": sum(predicted[key] for key in keys),
            "predicted_target_products": sum(raw_targets[key] for key in keys),
            "retained_target_products": sum(retained[key] for key in keys),
            "positive_genomes": positive,
            "recovery_percent": round(100 * positive / n, 4),
        })
    return {
        "selected_assays": list(selected),
        "validation_sequences": n,
        "genomes": genomes,
        "per_assay": per_assay,
        "profiles": [
            {"profile": profile, "positive_assays": profile.count("V"),
             "genome_count": count, "percentage": round(100 * count / n, 4)}
            for profile, count in sorted(profiles.items(), key=lambda item: (
                -item[0].count("V"), item[0]
            ))
        ],
        "distribution": [
            {"positive_assays": positive, "genome_count": distribution[positive],
             "percentage": round(100 * distribution[positive] / n, 4)}
            for positive in range(k, -1, -1)
        ],
    }


def read_tiled_pcr_recovery(
    validation_run: Path,
) -> tuple[dict[str, object], dict[Path, str]]:
    """Read only the existing PCR product tables and original FASTA metadata."""
    import json

    from .fasta import read_fasta
    from .run_management import sha256_file

    run = validation_run.expanduser().resolve()
    manifest_path = run / "validation_manifest.json"
    hashes = {manifest_path: sha256_file(manifest_path)}
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("Invalid validation manifest.")
    parent = manifest.get("parent_design")
    selected = manifest.get("selected_assays")
    if not isinstance(parent, dict) or str(parent.get("mode", "")).lower() != "tiled":
        raise ValueError("PCR recovery reporting requires a TILED run.")
    if (not isinstance(selected, list) or not selected
            or not all(isinstance(s, str) and s not in {"", ".", ".."} and Path(s).name == s
                       for s in selected)
            or len(set(selected)) != len(selected)):
        raise ValueError("Invalid selected assays in validation manifest.")
    database = manifest.get("validation_database")
    if not isinstance(database, dict):
        raise ValueError("Validation database metadata missing.")
    raw_path = database.get("retained_fasta_permanent") or database.get("retained_fasta")
    if not isinstance(raw_path, str) or not raw_path:
        raise ValueError("Retained FASTA path missing.")
    fasta = Path(raw_path).expanduser().resolve()
    hashes[fasta] = sha256_file(fasta)
    expected = database.get("retained_fasta_permanent_sha256") or database.get("retained_sha256")
    if expected is not None and expected != hashes[fasta]:
        raise ValueError("Retained FASTA differs from validation manifest.")
    genome_lengths = {hitid: len(seq) for hitid, seq in read_fasta(fasta)}
    if manifest.get("coverage_denominator_sequences", len(genome_lengths)) != len(genome_lengths):
        raise ValueError("PCR recovery count differs from validation denominator.")

    required = {"AmpID", "HitID", "ProductClass", "SizePass", "CoverageEligible"}
    products_by_scheme = {}
    for scheme in selected:
        path = run / "mfeprimer" / scheme / "amplicons_all.tsv"
        hashes[path] = sha256_file(path)
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            columns = reader.fieldnames or []
            if len(columns) != len(set(columns)) or not required.issubset(columns):
                raise ValueError(f"Invalid PCR product table schema: {path}")
            products_by_scheme[scheme] = list(reader)
    recovery = build_tiled_pcr_recovery(genome_lengths, selected, products_by_scheme)
    if any(sha256_file(path) != digest for path, digest in hashes.items()):
        raise RuntimeError("PCR recovery inputs changed during reading.")
    return recovery, hashes


def format_tiled_pcr_recovery(recovery: dict[str, object]) -> list[str]:
    """Compact bounded terminal presentation; tables retain all profiles."""
    selected = recovery["selected_assays"]
    k = len(selected)
    n = recovery["validation_sequences"]
    lines = [
        "A. Individual in silico PCR — TARGET recovery",
        "-" * 66,
        f"{'Scheme':<16} {'Predicted':>10} {'TARGET':>8} {'Retained':>9} {'PCR+':>7} {'Recovery':>10}",
        "-" * 66,
    ]
    for row in recovery["per_assay"]:
        lines.append(
            f"{row['scheme']:<16} {row['predicted_products']:>10} "
            f"{row['predicted_target_products']:>8} {row['retained_target_products']:>9} "
            f"{row['positive_genomes']:>7} {row['recovery_percent']:>9.2f}%"
        )
    lines.extend(["", "B. PCR recovery profiles (all validation genomes)", "-" * 66])
    compact = k > 8
    if compact:
        lines.append(f"{'Profile':<24} {'Genomes':>10} {'Percentage':>12}")
        lines.append("Profile positions follow the selected assay order in the report.")
    else:
        lines.append(", ".join(f"PCR{i}={s}" for i, s in enumerate(selected, 1)))
        lines.append("  ".join(f"PCR{i}" for i in range(1, k + 1))
                     + f"  {'Genomes':>10} {'Percentage':>12}")
    lines.append("-" * 66)
    visible = recovery["profiles"][:20]
    for row in visible:
        profile = row["profile"]
        if compact:
            displayed = profile if len(profile) <= 24 else profile[:21] + "..."
            prefix = f"{displayed:<24}"
        else:
            prefix = "  ".join(f"{symbol:^4}" for symbol in profile)
        lines.append(f"{prefix}  {row['genome_count']:>10} {row['percentage']:>11.2f}%")
    omitted = recovery["profiles"][20:]
    if omitted:
        count = sum(row["genome_count"] for row in omitted)
        lines.append(f"... {len(omitted)} additional profiles ({count} genomes); the final TSV/JSON contains all profiles.")
    lines.extend([
        f"TOTAL: {n} genomes (100.00%)",
        "V = >=1 retained TARGET product; X = no retained TARGET product.",
        "",
        "C. Amplicon recovery distribution",
        "-" * 42,
        f"{'Recovery':<12} {'Genomes':>10} {'Percentage':>12}",
    ])
    for row in recovery["distribution"]:
        label = f"{row['positive_assays']}/{k}"
        lines.append(f"{label:<12} {row['genome_count']:>10} {row['percentage']:>11.2f}%")
    lines.append("PCR recovery is not sequence breadth or experimental PCR success.")
    return lines


def _write_tiled_recovery_tables(
    directory: Path, recovery: dict[str, object], mapped_genomes: dict[str, dict[str, str]],
) -> None:
    """One joined genome table plus one observed profile distribution."""
    selected = recovery["selected_assays"]
    k = len(selected)
    genome_rows = []
    for hitid, row in recovery["genomes"].items():
        mapped = mapped_genomes[hitid]
        length = row["length_bp"]
        assigned = int(mapped["UniqueAlignedTargetBp"])
        state = (
            "NO_PREDICTED_TARGET" if not row["predicted_target_products"] else
            "NO_ELIGIBLE_TARGET" if not row["retained_target_products"] else
            "UNIQUE_ALIGNMENT_ASSIGNED" if assigned else "NO_UNIQUE_ALIGNMENT"
        )
        genome_rows.append([
            hitid, length, *row["retained_by_assay"], row["predicted_products"],
            row["predicted_target_products"], row["retained_target_products"],
            row["excluded_target_products"], row["positive_assays"], k,
            f"{100 * row['positive_assays'] / k:.4f}", row["profile"],
            row["multiple_product_assays"], mapped["UniqueCompleteQueries"],
            mapped["UniquePartialQueries"], mapped["AmbiguousAlignments"],
            mapped["NoAlignments"], assigned, length - assigned,
            mapped["UniqueAlignedTargetBreadthPercent"], mapped["CompleteQueryAlignedTargetBp"],
            mapped["CompleteQueryAlignedTargetBreadthPercent"], state,
        ])
    _write_tsv(directory / "genome_summary.tsv", [
        "HitID", "SequenceLengthBp", *[f"{s}_RetainedTargets" for s in selected],
        "PredictedProducts", "PredictedTargetProducts", "RetainedTargetProducts",
        "ExcludedTargetProducts", "PositiveAssays", "SelectedAssays", "PCRRecoveryPercent",
        "RecoveryProfile", "MultipleProductAssays", "UniqueCompleteQueries",
        "UniquePartialQueries", "AmbiguousAlignments", "NoAlignments",
        "UniqueAlignedTargetBp", "UncoveredBp", "UniqueAlignedTargetBreadthPercent",
        "CompleteQueryAlignedTargetBp", "CompleteQueryAlignedTargetBreadthPercent", "MappingStatus",
    ], genome_rows)
    _write_tsv(directory / "recovery_profiles.tsv", [
        *selected, "Profile", "PositiveAssays", "GenomeCount", "Percentage",
    ], [
        [*row["profile"], row["profile"], row["positive_assays"], row["genome_count"],
         f"{row['percentage']:.4f}"]
        for row in recovery["profiles"]
    ])


def write_tiled_individual_report(
    validation_run: Path,
    *,
    individual_dir: Path | None = None,
    visualization_dir: Path | None = None,
    output_dir: Path | None = None,
    show_recovery: bool = True,
) -> dict[str, Path]:
    """Summarize completed local alignment artifacts without running tools.

    The original validation manifest stays unchanged: it is a provenance
    input to individual mapping. A separate output directory records this
    stage, and an existing report is never silently overwritten.
    """
    import json
    import tempfile
    from collections import Counter
    from statistics import mean, median

    from .run_management import sha256_file
    from .tiled_visualization import load_individual_alignment

    run = validation_run.expanduser().resolve()
    manifest_path = run / "validation_manifest.json"
    manifest_hash = sha256_file(manifest_path)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("Validation manifest must be a JSON object.")
    parent = manifest.get("parent_design")
    if not isinstance(parent, dict) or str(parent.get("mode", "")).lower() != "tiled":
        raise ValueError("Individual alignment reporting requires a TILED run.")
    selected = manifest.get("selected_assays")
    if (not isinstance(selected, list) or not selected
            or not all(isinstance(s, str) and s for s in selected)
            or len(selected) != len(set(selected))):
        raise ValueError("Invalid selected assays in validation manifest.")

    source = (individual_dir or run / "tiled_individual_alignment").expanduser().resolve()
    output = (output_dir or run / "tiled_individual_reporting").expanduser().resolve()
    visual = (
        visualization_dir or run / "tiled_individual_visualization"
    ).expanduser().resolve()
    if visualization_dir is None and not visual.exists():
        combined = run / "tiled_visualization"
        if (combined / "tiled_visualization_summary.json").is_file():
            visual = combined.resolve()

    if output == run or any(output.is_relative_to(p) for p in (source, visual)):
        raise ValueError("Choose a report directory separate from source stages.")
    if output.exists():
        raise FileExistsError(f"Report already exists: {output}; use --output-dir.")

    def rel(path: Path) -> str:
        return str(path.relative_to(run)) if path.is_relative_to(run) else str(path)

    alignment_summary = source / "individual_alignment_summary.json"
    summary_hash = sha256_file(alignment_summary)
    alignment_metadata = json.loads(alignment_summary.read_text(encoding="utf-8"))
    if not isinstance(alignment_metadata, dict):
        raise ValueError("Invalid individual alignment summary.")
    hashes = {alignment_summary: summary_hash, manifest_path: manifest_hash}
    # Legacy reports have no artifact digests in their JSON. Snapshot their
    # materialized files before the reader validates and reconstructs them.
    if alignment_metadata.get("schema_version") == 1:
        for name in ("individual_alignments.tsv", "individual_genome_coverage.tsv",
                     "individual_assay_summary.tsv", "individual_assay_matrix.tsv",
                     "individual_mapping.bed", "individual_uncovered_regions.tsv"):
            path = source / name
            hashes[path] = sha256_file(path)
    data = load_individual_alignment(source, selected, manifest_path)
    input_paths = data.inputs
    if data.compact:
        # The compact reader verifies hashes before and after reading the
        # three artifacts. Reuse its verified snapshot rather than rehashing
        # later and accidentally certifying different content.
        verified = data.input_sha256
        if (not verified or verified.get(alignment_summary) != summary_hash
                or verified.get(manifest_path) != manifest_hash
                or set(verified) != {*input_paths, manifest_path}):
            raise RuntimeError("Compact alignment inputs changed while loading the report.")
        hashes.update(verified)
    elif set(input_paths) != set(hashes) - {manifest_path}:
        raise RuntimeError("Individual alignment layout changed while loading the report.")
    n = len(data.genomes)
    if "coverage_denominator_sequences" in manifest and (
        manifest["coverage_denominator_sequences"] != n
    ):
        raise ValueError("Report sequence count differs from validation denominator.")

    # PCR recovery is independent of alignment status. Verify the raw PCR
    # tables against the mapped product inventory, including filtered products.
    recovery, recovery_hashes = read_tiled_pcr_recovery(run)
    if recovery_hashes.get(manifest_path) != manifest_hash:
        raise RuntimeError("Validation manifest changed during PCR recovery.")
    hashes.update(recovery_hashes)
    mapped_products = {scheme: [] for scheme in selected}
    for row in data.products.values():
        mapped_products[row["Scheme"]].append(row)
    mapped_recovery = build_tiled_pcr_recovery(
        {hitid: int(row["SequenceLengthBp"]) for hitid, row in data.genomes.items()},
        selected, mapped_products,
    )
    if recovery != mapped_recovery:
        raise ValueError("Raw PCR recovery and mapped product inventory disagree.")
    # The alignment stage recorded hashes of the original retained FASTA and
    # product tables. Reject stale source files even if their counts agree.
    recorded_hashes = {
        Path(name).expanduser().resolve(): digest
        for name, digest in alignment_metadata["source_sha256"].items()
    }
    for path, digest in recovery_hashes.items():
        if recorded_hashes.get(path) != digest:
            raise ValueError(f"Alignment has a stale PCR recovery input: {path}")

    genomes = list(data.genomes.values())
    total_bp = sum(int(row["SequenceLengthBp"]) for row in genomes)
    states = Counter(row["AlignmentStatus"] for row in data.products.values())
    status_names = (
        "UNIQUE_COMPLETE_QUERY", "UNIQUE_PARTIAL_QUERY",
        "AMBIGUOUS_ALIGNMENT", "NO_ALIGNMENT", "NOT_EVALUATED",
    )

    def breadth(bp_column: str) -> dict[str, int | float]:
        spans = [int(row[bp_column]) for row in genomes]
        percentages = [
            100 * span / int(row["SequenceLengthBp"])
            for span, row in zip(spans, genomes)
        ]
        return {
            "covered_bp_sum": sum(spans),
            "uncovered_bp_sum": total_bp - sum(spans),
            "mean_sequence_breadth_percent": round(mean(percentages), 4),
            "median_sequence_breadth_percent": round(median(percentages), 4),
            "length_weighted_breadth_percent": round(100 * sum(spans) / total_bp, 4),
            "sequences_with_nonzero_breadth": sum(span > 0 for span in spans),
            "sequences_with_zero_breadth": sum(span == 0 for span in spans),
        }

    union = breadth("UniqueAlignedTargetBp")
    complete = breadth("CompleteQueryAlignedTargetBp")
    visualization: dict[str, object] = {"status": "NOT_AVAILABLE"}
    visual_summary = visual / "tiled_visualization_summary.json"
    if visual_summary.is_file() or visualization_dir is not None:
        hashes[visual_summary] = sha256_file(visual_summary)
        metadata = json.loads(visual_summary.read_text(encoding="utf-8"))
        if not isinstance(metadata, dict) or metadata.get("stage") != "tiled_visualization":
            raise ValueError("Unexpected visualization summary.")
        if metadata.get("individual_alignment_available") is True:
            if (metadata.get("selected_assays") != selected
                    or metadata.get("validation_sequences") != n
                    or metadata.get("individual_reference_consensus_used") is not False):
                raise ValueError("Individual visualization does not match the alignment report.")
            visual_hashes = metadata.get("source_sha256")
            if not isinstance(visual_hashes, dict):
                raise ValueError("Visualization source hashes are missing.")
            # Match by unique filename and content, allowing a relocated run.
            for path in [manifest_path, *input_paths]:
                recorded = [
                    digest for name, digest in visual_hashes.items()
                    if Path(name).name == path.name
                ]
                if recorded != [hashes[path]]:
                    raise ValueError(f"Visualization has a stale input: {path.name}")
            pdf = visual / "individual_genome_mapping.pdf"
            index = visual / "individual_genome_index.tsv"
            hashes[pdf] = sha256_file(pdf)
            hashes[index] = sha256_file(index)
            visual_output_hashes = metadata.get("individual_output_sha256")
            if data.compact or visual_output_hashes is not None:
                expected = {path.name: hashes[path] for path in (pdf, index)}
                if visual_output_hashes != expected:
                    raise ValueError("Individual visualization output hash mismatch (PDF or index).")
            visualization = {
                "status": "AVAILABLE",
                "summary": rel(visual_summary),
                "genome_pdf": rel(pdf),
                "genome_index": rel(index),
            }
        elif visualization_dir is not None:
            raise ValueError("Specified visualization has no individual genome report.")

    result = {
        "schema_version": 1,
        "stage": "tiled_individual_reporting",
        "path_base": "validation_run",
        "selected_assays": selected,
        "validation_sequences": n,
        "reference_consensus_used": False,
        "individual_alignment_layout": "compact" if data.compact else "legacy",
        "sequence_length_bp_sum": total_bp,
        "predicted_products": len(data.products),
        "eligible_target_products": sum(int(row["EligibleTargets"]) for row in genomes),
        "pcr_recovery": {
            key: value for key, value in recovery.items() if key != "genomes"
        },
        "genome_summary_tsv": rel(output / "genome_summary.tsv"),
        "recovery_profiles_tsv": rel(output / "recovery_profiles.tsv"),
        "mapping_assessment": (
            "EVALUATED" if sum(int(row["EligibleTargets"]) for row in genomes)
            else "NO_ELIGIBLE_TARGET_PRODUCTS"
        ),
        "alignment_status_counts": {state: states[state] for state in status_names},
        "unique_alignment_breadth": union,
        "complete_query_alignment_breadth": complete,
        "multiplex_assessed_by_this_report": False,
        "experimental_sequencing_assessed": False,
        "individual_alignment_summary": rel(alignment_summary),
        "individual_mapping_bed": rel(source / "individual_mapping.bed"),
        "individual_genome_coverage": None if data.compact else rel(source / "individual_genome_coverage.tsv"),
        "individual_assay_matrix": None if data.compact else rel(source / "individual_assay_matrix.tsv"),
        "individual_alignment_details": rel(source / "individual_alignments.tsv"),
        "individual_uncovered_regions": None if data.compact else rel(source / "individual_uncovered_regions.tsv"),
        "visualization": visualization,
        "source_sha256": {rel(path): digest for path, digest in hashes.items()},
        "limitations": [
            "Read-only summary of existing predicted-product alignments.",
            "PCR recovery counts distinct selected assays with at least one retained TARGET product.",
            "An X profile symbol means no retained TARGET product, not an experimental failure.",
            "Zero assigned bases with no eligible products does not mean an alignment failed.",
            "Each FASTA record has its own coordinate system; no common reference.",
            "Coverage is the union of assigned alignment blocks within each supplied record.",
            "Mean and median include every retained record, including zero-breadth records.",
            "Length-weighted breadth sums covered bases and record lengths across records.",
            "Complete-query alignment does not imply exact nucleotide identity.",
            "Ambiguous alignments are unassigned; zero breadth is not proof of PCR failure.",
            "Local aligned breadth is not experimental sequencing coverage or multiplex compatibility.",
        ],
    }
    lines = [
        "TILED VALIDATION — predicted-product report",
        "=" * 66,
        f"Validation sequences: {n}",
        f"Selected assays: {', '.join(selected)}",
        "Common reference / consensus: NOT USED",
        "",
    ]
    if show_recovery:
        lines.extend(format_tiled_pcr_recovery(recovery))
        lines.append("")
    lines.extend([
        "D. Individual genome mapping",
        "-" * 66,
        f"Predicted products: {result['predicted_products']}",
        f"Previously eligible TARGET products: {result['eligible_target_products']}",
        f"Mapping assessment: {result['mapping_assessment']}",
        *[f"  {state}: {states[state]}" for state in status_names],
        "",
        "E. Predicted-product alignment breadth",
        "-" * 66,
    ])
    if result["mapping_assessment"] == "NO_ELIGIBLE_TARGET_PRODUCTS":
        lines.append("No eligible TARGET products; zero assigned bases is NOT an alignment failure.")
    for label, values in (
        ("Unique alignments (complete + partial query)", union),
        ("Unique complete-query alignments only", complete),
    ):
        lines.extend([
            label,
            f"  Summed covered bases: {values['covered_bp_sum']} / {total_bp} bp",
            f"  Summed uncovered bases: {values['uncovered_bp_sum']} bp",
            f"  Mean per-record breadth: {values['mean_sequence_breadth_percent']:.2f}%",
            f"  Median per-record breadth: {values['median_sequence_breadth_percent']:.2f}%",
            f"  Length-weighted breadth: {values['length_weighted_breadth_percent']:.2f}%",
            f"  Records with zero assigned breadth: {values['sequences_with_zero_breadth']} / {n}",
            "",
        ])
    lines.extend([
        "F. Output files",
        "-" * 66,
        f"  Genome summary: {result['genome_summary_tsv']}",
        f"  PCR recovery profiles: {result['recovery_profiles_tsv']}",
        f"  Alignment details: {result['individual_alignment_details']}",
        f"  Mapping BED: {result['individual_mapping_bed']}",
        f"  Visual report: {visualization.get('genome_pdf', 'NOT AVAILABLE')}",
        f"  Visual index: {visualization.get('genome_index', 'NOT AVAILABLE')}",
        f"  JSON summary: {rel(output / 'tiled_individual_report.json')}",
        "",
        "Local alignment breadth is not experimental sequencing or multiplex QC.",
    ])

    # Publish only a complete report; preserve the original validation files.
    if any(sha256_file(path) != digest for path, digest in hashes.items()):
        raise RuntimeError("A report input changed during reading; no report published.")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".tiled_reporting_", dir=output.parent) as tmp:
        stage = Path(tmp)
        _write_tiled_recovery_tables(stage, recovery, data.genomes)
        (stage / "tiled_individual_report.json").write_text(
            json.dumps(result, indent=2) + "\n", encoding="utf-8"
        )
        if output.exists():
            raise FileExistsError(f"Report already exists: {output}")
        stage.rename(output)
    print("\n".join(lines))
    print(f"\nReport directory: {output}")
    return {
        # Legacy callers expect the "report" key; JSON is the final report.
        "report": output / "tiled_individual_report.json",
        "summary": output / "tiled_individual_report.json",
        "genome_summary": output / "genome_summary.tsv",
        "recovery_profiles": output / "recovery_profiles.tsv",
    }


def main(argv: list[str] | None = None) -> int:
    import argparse

    parser = argparse.ArgumentParser(description="Report completed individual TILED alignments.")
    parser.add_argument("--validation-run", type=Path, required=True)
    parser.add_argument("--individual-dir", type=Path, default=None)
    parser.add_argument("--visualization-dir", type=Path, default=None)
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument(
        "--pcr-recovery-only", action="store_true",
        help="Print PCR recovery profiles from existing PCR tables, without mapping or writing files.",
    )
    args = parser.parse_args(argv)
    if args.pcr_recovery_only and any(
        value is not None for value in (args.individual_dir, args.visualization_dir, args.output_dir)
    ):
        parser.error("--pcr-recovery-only is a read-only terminal report")
    try:
        if args.pcr_recovery_only:
            recovery, _ = read_tiled_pcr_recovery(args.validation_run)
            print("\n".join(format_tiled_pcr_recovery(recovery)))
            return 0
        write_tiled_individual_report(
            args.validation_run, individual_dir=args.individual_dir,
            visualization_dir=args.visualization_dir, output_dir=args.output_dir,
        )
    except (OSError, ValueError, RuntimeError, KeyError, TypeError) as error:
        parser.exit(1, f"ERROR: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
