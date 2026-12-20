# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aymane Faham
"""Visualize TILED mapping and multiplex results from a completed validation run.

This independent Workflow 02 stage READS existing TSV/JSON files; it never
runs MFEprimer, minimap2 or BLAST, and it never changes scientific results.

Visualizations (depending on available upstream stages):
  - Paginated HitID x varVAMP assay recovery heatmaps (all sequences included).
  - Per-assay recovery among reference-assessable sequences.
  - Designed amplicon intervals on the varVAMP reference (not observed coverage).
  - Local primer-binding breadth and, if mapped, aligned-reference breadth.
  - Gap-category counts (different coordinate systems remain separate).
  - Physical-pool cross-amplicon and cross-dimer interaction matrices.
  - Individual predicted-product alignment maps (one multipage PDF and a page
    index, optional PNG/SVG), with no consensus. Compact alignment reports
    reconstruct derived statistics in memory from the product TSV and BED.
    Individual-only visualization does not duplicate the tabular summaries
    with additional heatmap or breadth-distribution images.

An absent PAF alignment is NOT an amplification failure. Unresolved dimer
assignments are NOT shown as zero cross-assay dimers. In-silico recovery and
binding-span breadth are not experimental PCR success or sequencing breadth.

Dependency: matplotlib (conda install matplotlib).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from typing import Any


RECOVERED_SIZE = "RECOVERED_LOCUS_AND_SIZE"
RECOVERED_UNTESTED = "RECOVERED_LOCUS_SIZE_NOT_TESTED"
RECOVERED_OUTSIDE = "RECOVERED_LOCUS_OUTSIDE_SIZE_BAND"
RECOVERED = {RECOVERED_SIZE, RECOVERED_UNTESTED, RECOVERED_OUTSIDE}
ASSESSABLE = RECOVERED | {"NO_EXPECTED_LOCUS_PRODUCT"}
STATUS_LABELS = {
    RECOVERED_SIZE: "Locus + size",
    RECOVERED_UNTESTED: "Locus, size untested",
    RECOVERED_OUTSIDE: "Locus, size outside",
    "NO_EXPECTED_LOCUS_PRODUCT": "No predicted locus product",
    "REGION_PARTIALLY_ALIGNED": "Region partly aligned",
    "REGION_NOT_ALIGNED": "Region not aligned",
    "UNMAPPED_SEQUENCE": "Unmapped sequence",
    "NOT_ASSESSED": "Reference not assessed",
}
STATUS_ORDER = list(STATUS_LABELS)
RECOVERY_COLUMNS = {
    "HitID", "Scheme", "Pool", "ExpectedSizeBp",
    "ReferenceStart0", "ReferenceEnd0", "AssayStatus",
    "ReferenceRegionStatus", "TargetProducts", "ExpectedLocusProducts",
    "ExpectedLocusSizePass",
}
GENOME_COLUMNS = {
    "HitID", "SequenceLengthBp", "LocalTargetBindingBreadthPercent",
    "ReferenceAlignmentStatus", "ReferenceAlignedPercent",
    "ExpectedLocusBreadthOfReferencePercent",
}
PAIR_COLUMNS = {
    "Pool", "Experiment", "SchemeA", "SchemeB", "CrossAmplicons",
    "CrossDimersParsed", "DimerClassificationStatus",
}
POOL_COLUMNS = {
    "Pool", "Experiment", "Assays", "PotentialProducts",
    "CrossAssayProducts", "DimersReported", "StructureDetailsComplete",
}
ASSAY_SUMMARY_COLUMNS = [
    "Scheme", "Pool", "ExpectedSizeBp", "ReferenceStart0", "ReferenceEnd0",
    "AllValidationSequences", "AssessableSequences", "RecoveredLocus",
    "RecoveredLocusAndSize", "RecoveredLocusSizeNotTested",
    "RecoveredLocusOutsideSizeBand", "NoPredictedLocusProduct",
    "UnassessableSequences", "RecoveryPercentOfAssessable",
    "SizePassPercentOfAssessable",
]


@dataclass(frozen=True)
class MappingData:
    selected: list[str]
    alignment_executed: bool
    hitids: list[str]
    statuses: dict[tuple[str, str], str]
    by_scheme: dict[str, list[dict[str, str]]]
    genomes: dict[str, dict[str, str]]
    recovery_rows: list[dict[str, str]]
    gaps: list[dict[str, str]]
    inputs: list[Path]


@dataclass(frozen=True)
class MultiplexData:
    pools: list[dict[str, str]]
    pairs: dict[tuple[str, str, str], dict[str, str]]
    inputs: list[Path]


def _read_tsv(path: Path, required: set[str]) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing prerequisite file: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        if len(columns) != len(set(columns)):
            raise ValueError(f"Repeated column names in {path}")
        missing = required - set(columns)
        if missing:
            raise ValueError(f"{path}: missing columns {', '.join(sorted(missing))}")
        return list(reader)


def _write_tsv(path: Path, columns: list[str], rows: list[list[object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(columns)
        for row in rows:
            if len(row) != len(columns):
                raise RuntimeError(f"Internal TSV schema mismatch in {path.name}")
            writer.writerow(row)


def _read_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing prerequisite file: {path}")
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"Expected a JSON object: {path}")
    return value


def _integer(raw: str, label: str) -> int:
    try:
        value = int(raw)
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid integer {label}: {raw!r}") from error
    if value < 0:
        raise ValueError(f"Negative {label}: {value}")
    return value


def _percentage(raw: str, label: str) -> float | None:
    if raw is None or not str(raw).strip():
        return None
    try:
        value = float(raw)
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid percentage {label}: {raw!r}") from error
    if not math.isfinite(value) or not 0 <= value <= 100.0001:
        raise ValueError(f"Out-of-range percentage {label}: {value}")
    return value


def _natural_key(name: str) -> tuple[tuple[int, str | int], ...]:
    return tuple(
        (1, int(part)) if part.isdigit() else (0, part.casefold())
        for part in re.split(r"(\d+)", name)
    )


def _digest(path: Path) -> str:
    result = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            result.update(chunk)
    return result.hexdigest()


def load_mapping(directory: Path, selected: list[str]) -> MappingData:
    """Load the exact TSV schema produced by tiled_mapping.py."""
    summary_file = directory / "tiled_mapping_summary.json"
    summary = _read_json(summary_file)
    if summary.get("stage") != "tiled_mapping":
        raise ValueError(f"Not a tiled_mapping summary: {summary_file}")
    if summary.get("selected_assays") != selected:
        raise ValueError("TILED mapping assays differ from validation_manifest.json")
    aligned = summary.get("reference_alignment_executed")
    if not isinstance(aligned, bool):
        raise ValueError("Missing reference_alignment_executed in mapping summary")

    recovery_file = directory / "tiled_recovery_by_hitid.tsv"
    genome_file = directory / "tiled_genome_coverage.tsv"
    matrix_file = directory / "tiled_recovery_matrix.tsv"
    gaps_file = directory / "tiled_uncovered_regions.tsv"
    rows = _read_tsv(recovery_file, RECOVERY_COLUMNS)
    genome_rows = _read_tsv(genome_file, GENOME_COLUMNS)
    matrix_rows = _read_tsv(matrix_file, {"HitID", *selected})
    gap_rows = _read_tsv(gaps_file, {"HitID", "CoordinateSystem", "Interpretation"})

    genomes: dict[str, dict[str, str]] = {}
    for row in genome_rows:
        hitid = row["HitID"]
        if not hitid or hitid in genomes:
            raise ValueError(f"Invalid/duplicate genome HitID: {hitid!r}")
        _integer(row["SequenceLengthBp"], f"length for {hitid}")
        _percentage(row["LocalTargetBindingBreadthPercent"], f"local breadth for {hitid}")
        _percentage(row["ReferenceAlignedPercent"], f"aligned reference for {hitid}")
        _percentage(row["ExpectedLocusBreadthOfReferencePercent"], f"locus breadth for {hitid}")
        genomes[hitid] = row

    statuses: dict[tuple[str, str], str] = {}
    by_scheme: dict[str, list[dict[str, str]]] = {scheme: [] for scheme in selected}
    for row in rows:
        key = row["HitID"], row["Scheme"]
        if key[0] not in genomes or key[1] not in by_scheme or key in statuses:
            raise ValueError(f"Unknown/duplicate recovery row: {key}")
        status = row["AssayStatus"]
        if status not in STATUS_LABELS:
            raise ValueError(f"Unknown tiled_mapping.py assay status {status!r}")
        if not aligned and status != "NOT_ASSESSED":
            raise ValueError("Recovery claimed without a reference alignment")
        expected = _integer(row["ExpectedSizeBp"], f"size {key}")
        start = _integer(row["ReferenceStart0"], f"start {key}")
        end = _integer(row["ReferenceEnd0"], f"end {key}")
        if expected < 1 or end - start != expected:
            raise ValueError(f"Invalid reference assay interval for {key}")
        for name in ("TargetProducts", "ExpectedLocusProducts", "ExpectedLocusSizePass"):
            _integer(row[name], f"{name} {key}")
        statuses[key] = status
        by_scheme[key[1]].append(row)

    expected = {(hitid, scheme) for hitid in genomes for scheme in selected}
    if set(statuses) != expected:
        missing = sorted(expected - set(statuses))
        raise ValueError(f"Missing recovery matrix entries: {missing[:5]}")
    if len(matrix_rows) != len(genomes):
        raise ValueError("Recovery matrix and genome table have different row counts")
    seen_matrix: set[str] = set()
    for row in matrix_rows:
        hitid = row["HitID"]
        if hitid not in genomes or hitid in seen_matrix:
            raise ValueError(f"Unknown/duplicate HitID in recovery matrix: {hitid}")
        seen_matrix.add(hitid)
        for scheme in selected:
            if row[scheme] != statuses[(hitid, scheme)]:
                raise ValueError(f"Recovery matrix disagrees with TSV for {hitid}/{scheme}")
    for row in gap_rows:
        if row["HitID"] not in genomes:
            raise ValueError(f"Unknown gap HitID {row['HitID']!r}")
    if summary.get("validation_sequences") != len(genomes):
        raise ValueError("Genome count conflicts with mapping summary")
    return MappingData(
        selected, aligned, list(genomes), statuses, by_scheme, genomes, rows,
        gap_rows, [summary_file, recovery_file, genome_file, matrix_file, gaps_file],
    )


def load_multiplex(directory: Path, selected: list[str]) -> MultiplexData:
    """Load only completed pool analyses; separate physical from stress-test pools."""
    summary_file = directory / "tiled_multiplex_summary.json"
    summary = _read_json(summary_file)
    if summary.get("stage") != "tiled_multiplex" or summary.get("executed") is not True:
        raise ValueError("Multiplex summary does not identify a completed analysis")
    if summary.get("selected_assays") != selected:
        raise ValueError("TILED multiplex assays differ from validation_manifest.json")
    pool_file = directory / "multiplex_pool_summary.tsv"
    pair_file = directory / "multiplex_pairwise_interactions.tsv"
    pools = _read_tsv(pool_file, POOL_COLUMNS)
    pairs = _read_tsv(pair_file, PAIR_COLUMNS)
    if not pools:
        raise ValueError("A completed multiplex analysis must contain pool rows")
    by_pool: dict[tuple[str, str], list[str]] = {}
    for row in pools:
        key = row["Pool"], row["Experiment"]
        if not key[0] or key in by_pool:
            raise ValueError(f"Invalid/duplicate multiplex pool: {key}")
        if key[1] not in {"PHYSICAL_POOL", "ALL_POOLS_STRESS_TEST"}:
            raise ValueError(f"Unknown multiplex experiment {key[1]!r}")
        assays = row["Assays"].split(",")
        if not assays or len(assays) != len(set(assays)) or not set(assays) <= set(selected):
            raise ValueError(f"Unknown/duplicate assays in pool {key}")
        _integer(row["CrossAssayProducts"], f"cross products {key}")
        _integer(row["PotentialProducts"], f"products {key}")
        _integer(row["DimersReported"], f"dimers {key}")
        by_pool[key] = assays

    pair_data: dict[tuple[str, str, str], dict[str, str]] = {}
    for row in pairs:
        pool, experiment = row["Pool"], row["Experiment"]
        key = pool, experiment
        if key not in by_pool:
            raise ValueError(f"Pair refers to unknown multiplex pool: {key}")
        a, b = row["SchemeA"], row["SchemeB"]
        if a == b or a not in by_pool[key] or b not in by_pool[key]:
            raise ValueError(f"Invalid cross-assay pair: {pool} {a}/{b}")
        a, b = sorted((a, b), key=_natural_key)
        pair_key = pool, a, b
        # A pool may appear as physical and stress test with different IDs,
        # but never twice under the same name.
        if pair_key in pair_data:
            raise ValueError(f"Duplicate cross-assay pair: {pair_key}")
        _integer(row["CrossAmplicons"], f"cross amplicons {pair_key}")
        state = row["DimerClassificationStatus"]
        if state not in {"COMPLETE", "INCOMPLETE_OR_UNRESOLVED"}:
            raise ValueError(f"Invalid dimer status for {pair_key}: {state}")
        if state == "COMPLETE":
            _integer(row["CrossDimersParsed"], f"cross dimers {pair_key}")
        elif row["CrossDimersParsed"].strip():
            raise ValueError(f"Incomplete dimer status with numeric value: {pair_key}")
        pair_data[pair_key] = row

    for row in pools:
        pool, experiment = row["Pool"], row["Experiment"]
        assays = sorted(by_pool[(pool, experiment)], key=_natural_key)
        for a, b in combinations(assays, 2):
            if (pool, a, b) not in pair_data:
                raise ValueError(f"Missing multiplex interaction {pool}: {a}/{b}")
    return MultiplexData(pools, pair_data, [summary_file, pool_file, pair_file])


def _plot_library():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import matplotlib.colors as colors
        import matplotlib.patches as patches
    except ImportError as error:
        raise RuntimeError(
            "matplotlib is required for charts: conda install matplotlib"
        ) from error
    return plt, colors, patches


def _save_plot(fig: Any, stem: Path, formats: str, dpi: int) -> list[Path]:
    plt, _, _ = _plot_library()
    generated = []
    for extension in (("png", "svg") if formats == "both" else (formats,)):
        path = stem.with_suffix("." + extension)
        fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor="white")
        generated.append(path)
    plt.close(fig)
    return generated


def _assay_statistics(data: MappingData) -> list[dict[str, object]]:
    stats: list[dict[str, object]] = []
    for scheme in data.selected:
        rows = data.by_scheme[scheme]
        counts = Counter(row["AssayStatus"] for row in rows)
        assessable = sum(counts[state] for state in ASSESSABLE)
        first = rows[0]  # there is one row per genome and at least one genome
        for row in rows[1:]:
            for key in ("Pool", "ExpectedSizeBp", "ReferenceStart0", "ReferenceEnd0"):
                if row[key] != first[key]:
                    raise ValueError(f"Conflicting design reference metadata for {scheme}")
        recovered = sum(counts[state] for state in RECOVERED)
        stats.append({
            "scheme": scheme,
            "pool": first["Pool"],
            "size": int(first["ExpectedSizeBp"]),
            "start": int(first["ReferenceStart0"]),
            "end": int(first["ReferenceEnd0"]),
            "total": len(rows),
            "assessable": assessable,
            "recovered": recovered,
            "size_ok": counts[RECOVERED_SIZE],
            "size_not_tested": counts[RECOVERED_UNTESTED],
            "size_outside": counts[RECOVERED_OUTSIDE],
            "no_product": counts["NO_EXPECTED_LOCUS_PRODUCT"],
            "unassessable": len(rows) - assessable,
            "recovery_pct": round(100 * recovered / assessable, 4) if assessable else None,
            "size_pct": round(100 * counts[RECOVERED_SIZE] / assessable, 4) if assessable else None,
        })
    return stats


def _recovery_heatmaps(
    data: MappingData, output: Path, *, page_size: int, formats: str,
    dpi: int, sort: str,
) -> list[Path]:
    plt, colors, _ = _plot_library()
    genomes = list(data.hitids)
    if sort == "length":
        genomes.sort(key=lambda item: (-int(data.genomes[item]["SequenceLengthBp"]), item))
    else:
        genomes.sort(key=_natural_key)

    cmap = plt.get_cmap("tab20", len(STATUS_ORDER))
    indexed = {status: idx for idx, status in enumerate(STATUS_ORDER)}
    saved: list[Path] = []
    pages = (len(genomes) + page_size - 1) // page_size
    for page in range(pages):
        subset = genomes[page * page_size : (page + 1) * page_size]
        matrix = [
            [indexed[data.statuses[(hitid, scheme)]] for scheme in data.selected]
            for hitid in subset
        ]
        fig, ax = plt.subplots(figsize=(max(10, 0.85 * len(data.selected) + 5),
                                        max(4.5, 0.27 * len(subset) + 2.7)))
        image = ax.imshow(matrix, aspect="auto", interpolation="none", cmap=cmap,
                          vmin=-0.5, vmax=len(STATUS_ORDER) - 0.5)
        ax.set_xticks(range(len(data.selected)), labels=data.selected, rotation=45, ha="right")
        ax.set_yticks(range(len(subset)), labels=subset, fontsize=7)
        ax.tick_params(length=0)
        ax.set_xlabel("Original varVAMP assay identifier")
        ax.set_ylabel("Validation HitID")
        note = (
            "Reference alignment available; no product = failure only at assessable loci"
            if data.alignment_executed else
            "NO REFERENCE ALIGNMENT: locus recovery remains NOT ASSESSED"
        )
        ax.set_title(f"TILED recovery matrix — page {page + 1}/{pages}\n{note}", fontsize=11)
        cbar = fig.colorbar(image, ax=ax, ticks=range(len(STATUS_ORDER)),
                            fraction=0.04, pad=0.04)
        cbar.ax.set_yticklabels([STATUS_LABELS[status] for status in STATUS_ORDER], fontsize=8)
        fig.tight_layout()
        saved.extend(_save_plot(fig, output / f"recovery_heatmap_{page + 1:03d}", formats, dpi))
    return saved


def _assay_recovery_plot(
    stats: list[dict[str, object]], output: Path, formats: str, dpi: int,
) -> list[Path]:
    plt, _, _ = _plot_library()
    schemes = [str(row["scheme"]) for row in stats]
    total = [int(row["assessable"]) for row in stats]
    fig, ax = plt.subplots(figsize=(max(9, 0.95 * len(schemes) + 3), 6))
    bottom = [0.0] * len(schemes)
    for name, key in (
        ("Recovered: size within margin", "size_ok"),
        ("Recovered: size not assessed", "size_not_tested"),
        ("Recovered: size outside margin", "size_outside"),
        ("No expected-locus product", "no_product"),
    ):
        values = [100.0 * int(row[key]) / n if n else 0.0
                  for row, n in zip(stats, total)]
        ax.bar(range(len(schemes)), values, bottom=bottom, label=name, width=0.75)
        bottom = [a + b for a, b in zip(bottom, values)]
    for idx, n in enumerate(total):
        ax.text(idx, 102, f"n={n}" if n else "n=0 / N.A.",
                ha="center", va="bottom", rotation=90, fontsize=8)
    ax.set_ylim(0, 126)
    ax.set_ylabel("Fraction of assessable HitIDs (%)")
    ax.set_xticks(range(len(schemes)), labels=schemes, rotation=45, ha="right")
    ax.set_title("Predicted TILED assay recovery (unassessable HitIDs excluded)")
    ax.legend(fontsize=8, loc="upper right", ncol=2)
    ax.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    return _save_plot(fig, output / "assay_recovery_assessable", formats, dpi)


def _reference_design_plot(
    stats: list[dict[str, object]], alignment: bool, output: Path,
    formats: str, dpi: int,
) -> list[Path]:
    plt, _, _ = _plot_library()
    ordered = sorted(stats, key=lambda row: (int(row["start"]), str(row["scheme"])))
    fig, ax = plt.subplots(figsize=(12, max(4.5, 0.55 * len(ordered) + 2.0)))
    for y, row in enumerate(ordered):
        start, end = int(row["start"]), int(row["end"])
        ax.barh(y, end - start, left=start, height=0.65)
        frac = row["recovery_pct"]
        label = f"pool {row['pool']}  |  {frac:.1f}% of assessable" if frac is not None else f"pool {row['pool']}  |  N.A."
        ax.text(end + max(1, int(max(s["end"] for s in ordered) * 0.006)),
                y, label, va="center", fontsize=8)
    ax.set_yticks(range(len(ordered)), labels=[str(row["scheme"]) for row in ordered])
    ax.invert_yaxis()
    ax.set_xlabel("Position on the varVAMP design reference (0-based; end exclusive)")
    ax.set_xlim(0, max(int(row["end"]) for row in ordered) * 1.42)
    ax.set_title("Designed amplicon intervals — NOT observed genome coverage" +
                 ("\nPercentages use only reference-assessable HitIDs" if alignment else
                  "\nNo PAF alignment: recovery percentages unavailable"))
    ax.grid(axis="x", alpha=0.2)
    fig.tight_layout()
    return _save_plot(fig, output / "reference_design_intervals", formats, dpi)


def _local_breadth_plot(data: MappingData, output: Path, formats: str, dpi: int) -> list[Path]:
    plt, _, _ = _plot_library()
    values = [
        _percentage(row["LocalTargetBindingBreadthPercent"], f"local {hitid}")
        for hitid, row in data.genomes.items()
    ]
    numbers = [value for value in values if value is not None]
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.hist(numbers, bins=20, range=(0, 100), edgecolor="white")
    ax.set_xlim(0, 100)
    ax.set_xlabel("Union of MFEprimer TARGET template-binding spans / local FASTA length (%)")
    ax.set_ylabel("Validation sequences")
    ax.set_title(f"Local primer-binding breadth (not whole-amplicon breadth), N={len(numbers)}")
    ax.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    return _save_plot(fig, output / "local_binding_breadth_distribution", formats, dpi)


def _reference_breadth_plot(data: MappingData, output: Path, formats: str, dpi: int) -> list[Path]:
    if not data.alignment_executed:
        return []
    plt, _, _ = _plot_library()
    x, y = [], []
    for hitid, row in data.genomes.items():
        # An unmapped sequence is not evidence that its region was absent.
        # Its 0% alignment is documented in the TSV, but not interpreted
        # as an observed reference-locus coverage measurement here.
        if row["ReferenceAlignmentStatus"] in {"UNMAPPED", "NOT_ASSESSED"}:
            continue
        aligned = _percentage(row["ReferenceAlignedPercent"], f"reference {hitid}")
        recovered = _percentage(row["ExpectedLocusBreadthOfReferencePercent"], f"locus {hitid}")
        if aligned is not None and recovered is not None:
            x.append(aligned)
            y.append(recovered)
    if not x:
        return []
    fig, ax = plt.subplots(figsize=(8.5, 6))
    ax.scatter(x, y, s=20, alpha=0.6)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.set_xlabel("Design-reference bases aligned (%)")
    ax.set_ylabel("Expected-locus validated binding bases / design reference (%)")
    ax.set_title(f"Reference alignment vs binding-span breadth (N={len(x)})")
    ax.grid(alpha=0.2)
    fig.tight_layout()
    return _save_plot(fig, output / "reference_alignment_vs_locus_breadth", formats, dpi)


def _gap_plot(data: MappingData, output: Path, formats: str, dpi: int) -> list[Path]:
    if not data.gaps:
        return []
    plt, _, _ = _plot_library()
    counts = Counter((row["CoordinateSystem"], row["Interpretation"]) for row in data.gaps)
    labels = [f"{system}: {status}" for system, status in counts]
    fig, ax = plt.subplots(figsize=(max(9, max(map(len, labels)) * 0.13),
                                    max(4, 0.6 * len(labels) + 2)))
    ax.barh(range(len(labels)), list(counts.values()))
    ax.set_yticks(range(len(labels)), labels=labels, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Number of reported intervals (not base pairs)")
    ax.set_title("Uncovered / unaligned interval classes — distinct coordinate systems")
    ax.grid(axis="x", alpha=0.2)
    fig.tight_layout()
    return _save_plot(fig, output / "uncovered_interval_categories", formats, dpi)


def _pool_counts_plot(data: MultiplexData, output: Path, formats: str, dpi: int) -> list[Path]:
    plt, _, _ = _plot_library()
    labels = [
        row["Pool"] + (" [stress]" if row["Experiment"] != "PHYSICAL_POOL" else "")
        for row in data.pools
    ]
    vals = [_integer(row["CrossAssayProducts"], row["Pool"]) for row in data.pools]
    fig, ax = plt.subplots(figsize=(max(8, len(labels) * 1.6 + 2), 5))
    ax.bar(range(len(labels)), vals)
    ax.set_xticks(range(len(labels)), labels=labels, rotation=35, ha="right")
    ax.set_ylabel("Predicted cross-assay PCR products")
    ax.set_title("MFEprimer3 predicted cross-products per primer pool")
    ax.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    return _save_plot(fig, output / "multiplex_cross_products_by_pool", formats, dpi)


def _interaction_heatmap(
    assays: list[str], pair_rows: dict[tuple[str, str, str], dict[str, str]],
    pool: str, experiment: str, kind: str, output: Path, formats: str, dpi: int,
) -> list[Path]:
    """Represent missing dimer classifications as NaN, NEVER as zero."""
    if len(assays) < 2:
        return []
    plt, _, _ = _plot_library()
    import numpy as np  # matplotlib dependency

    matrix = np.full((len(assays), len(assays)), np.nan, dtype=float)
    for i, a in enumerate(assays):
        for j, b in enumerate(assays):
            if j <= i:
                continue
            x, y = sorted((a, b), key=_natural_key)
            row = pair_rows[(pool, x, y)]
            if kind == "amplicons":
                value = float(row["CrossAmplicons"])
            else:
                value = (float(row["CrossDimersParsed"])
                         if row["DimerClassificationStatus"] == "COMPLETE" else math.nan)
            matrix[i, j] = matrix[j, i] = value

    fig, ax = plt.subplots(figsize=(max(6, len(assays) * 0.85 + 2.5),
                                    max(5.5, len(assays) * 0.75 + 2.3)))
    masked = np.ma.masked_invalid(matrix)
    image = ax.imshow(masked, cmap="viridis", interpolation="none", vmin=0,
                      vmax=max(1, float(np.nanmax(matrix)) if np.isfinite(matrix).any() else 1))
    ax.set_xticks(range(len(assays)), labels=assays, rotation=45, ha="right")
    ax.set_yticks(range(len(assays)), labels=assays)
    for i in range(len(assays)):
        for j in range(len(assays)):
            text = "—" if i == j else "?" if math.isnan(matrix[i, j]) else str(int(matrix[i, j]))
            ax.text(j, i, text, ha="center", va="center", fontsize=9)
    fig.colorbar(image, ax=ax, label="Predicted count")
    suffix = " (all-pools stress test)" if experiment == "ALL_POOLS_STRESS_TEST" else " (physical pool)"
    ax.set_title(f"{pool}: cross-assay {kind}{suffix}\n? = dimer details incomplete/unresolved")
    fig.tight_layout()
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", pool)
    return _save_plot(fig, output / f"multiplex_{safe}_{kind}", formats, dpi)


# Individual alignment visualizations are separate from reference-dependent
# recovery plots. All coordinates below are local to one source FASTA record.
_INDIVIDUAL_UNIQUE = {"UNIQUE_COMPLETE_QUERY", "UNIQUE_PARTIAL_QUERY"}
_INDIVIDUAL_PRODUCT_STATES = _INDIVIDUAL_UNIQUE | {
    "AMBIGUOUS_ALIGNMENT", "NO_ALIGNMENT", "NOT_EVALUATED",
}
_INDIVIDUAL_STATES = [
    "UNIQUE_COMPLETE_QUERY", "UNIQUE_PARTIAL_QUERY", "AMBIGUOUS_ALIGNMENT",
    "NO_ALIGNMENT", "NO_ELIGIBLE_TARGET", "NO_PREDICTED_TARGET",
]
_INDIVIDUAL_STATE_LABELS = {
    "UNIQUE_COMPLETE_QUERY": "Unique, complete query",
    "UNIQUE_PARTIAL_QUERY": "Unique, partial query",
    "AMBIGUOUS_ALIGNMENT": "Ambiguous, unassigned",
    "NO_ALIGNMENT": "No alignment",
    "NO_ELIGIBLE_TARGET": "No eligible target",
    "NO_PREDICTED_TARGET": "No predicted target",
    "NOT_EVALUATED": "Not evaluated",
}
_INDIVIDUAL_COLORS = ["#257b67", "#e4a44c", "#8f72b6", "#c76864", "#a8a8a8", "#f0f0f0"]


@dataclass(frozen=True)
class IndividualData:
    selected: list[str]
    genomes: dict[str, dict[str, str]]
    products: dict[tuple[str, str, int], dict[str, str]]
    by_hitid: dict[str, list[tuple[str, str, int]]]
    blocks: dict[tuple[str, str, int], list[tuple[int, int]]]
    statuses: dict[tuple[str, str], str]
    covered: dict[str, list[tuple[int, int]]]
    gaps: dict[str, list[tuple[int, int]]]
    inputs: list[Path]
    compact: bool = False
    input_sha256: dict[Path, str] | None = None


_INDIVIDUAL_COUNT_FIELDS = (
    "PredictedProducts", "TargetProducts", "EligibleTargets", "UniqueCompleteQueries",
    "UniquePartialQueries", "AmbiguousAlignments", "NoAlignments",
)


def _merge_local_blocks(blocks: list[tuple[int, int]]) -> list[tuple[int, int]]:
    merged: list[list[int]] = []
    for start, end in sorted(blocks):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(start, end) for start, end in merged]


def _local_gap_blocks(blocks: list[tuple[int, int]], length: int) -> list[tuple[int, int]]:
    result: list[tuple[int, int]] = []
    cursor = 0
    for start, end in blocks:
        if start > cursor:
            result.append((cursor, start))
        cursor = end
    if cursor < length:
        result.append((cursor, length))
    return result


def _local_block_bases(blocks: list[tuple[int, int]]) -> int:
    return sum(end - start for start, end in _merge_local_blocks(blocks))


def load_individual_alignment(
    directory: Path, selected: list[str], validation_file: Path,
) -> IndividualData:
    """Read and cross-check the individual-alignment report without realigning."""
    summary_file = directory / "individual_alignment_summary.json"
    summary_hash = _digest(summary_file)
    summary = _read_json(summary_file)
    compact = summary.get("schema_version") == 2
    if (summary.get("stage") != "tiled_individual_alignment"
            or summary.get("schema_version") not in {1, 2}
            or summary.get("reference_consensus_used") is not False):
        raise ValueError("Unexpected individual-alignment report schema or reference mode")
    if summary.get("selected_assays") != selected:
        raise ValueError("Individual alignment assays differ from validation manifest")
    sources = summary.get("source_sha256")
    if not isinstance(sources, dict):
        raise ValueError("Individual alignment report lacks source hashes")
    manifest_hashes = [
        digest for path, digest in sources.items()
        if Path(path).name == "validation_manifest.json"
    ]
    manifest_hash = _digest(validation_file)
    if manifest_hashes != [manifest_hash]:
        raise ValueError("Individual alignment report belongs to another validation manifest")

    paths = {
        name: directory / name for name in (
            "individual_alignments.tsv", "individual_genome_coverage.tsv",
            "individual_assay_summary.tsv", "individual_assay_matrix.tsv",
            "individual_mapping.bed", "individual_uncovered_regions.tsv",
        )
    }
    input_hashes = {summary_file: summary_hash, validation_file: manifest_hash}
    pools: dict[str, str] = {}
    if compact:
        paths = {name: paths[name] for name in ("individual_alignments.tsv", "individual_mapping.bed")}
        if summary.get("artifact_layout") != "compact":
            raise ValueError("Invalid compact individual-alignment layout")
        expected_hashes = summary.get("output_sha256")
        if not isinstance(expected_hashes, dict) or set(expected_hashes) != set(paths):
            raise ValueError("Compact individual mapping lacks complete output hashes")
        for name, path in paths.items():
            input_hashes[path] = _digest(path)
            if input_hashes[path] != expected_hashes[name]:
                raise ValueError(f"Compact individual mapping artifact hash mismatch: {name}")
        raw_lengths = summary.get("genome_lengths")
        raw_pools = summary.get("assay_pools")
        if not isinstance(raw_lengths, dict) or any(
            not hitid or type(length) is not int or length <= 0 for hitid, length in raw_lengths.items()
        ):
            raise ValueError("Invalid compact individual genome lengths")
        if not isinstance(raw_pools, dict) or set(raw_pools) != set(selected) or any(
            not isinstance(pool, str) for pool in raw_pools.values()
        ):
            raise ValueError("Invalid compact individual assay pools")
        pools = raw_pools
        genome_rows = [{"HitID": hitid, "SequenceLengthBp": str(length)}
                       for hitid, length in raw_lengths.items()]
    else:
        genome_rows = _read_tsv(paths["individual_genome_coverage.tsv"], {
            "HitID", "SequenceLengthBp", *_INDIVIDUAL_COUNT_FIELDS,
            "UniqueAlignedTargetBp", "UniqueAlignedTargetBreadthPercent",
            "CompleteQueryAlignedTargetBp", "CompleteQueryAlignedTargetBreadthPercent",
        })
    genomes: dict[str, dict[str, str]] = {}
    lengths: dict[str, int] = {}
    for row in genome_rows:
        hitid = row["HitID"]
        length = _integer(row["SequenceLengthBp"], f"sequence length {hitid}")
        if not hitid or hitid in genomes or not length:
            raise ValueError(f"Invalid or duplicate individual genome: {hitid!r}")
        genomes[hitid], lengths[hitid] = row, length
    if not genomes or summary.get("validation_sequences") != len(genomes):
        raise ValueError("Individual genome count conflicts with alignment summary")
    manifest = _read_json(validation_file)
    if manifest.get("coverage_denominator_sequences", len(genomes)) != len(genomes):
        raise ValueError("Individual genome count conflicts with validation denominator")

    product_rows = _read_tsv(paths["individual_alignments.tsv"], {
        "HitID", "Scheme", "Pool", "AmpID", "ProductClass", "SizePass", "CoverageEligible",
        "AlignmentStatus", "Strand", "GenomeStart0", "GenomeEnd0", "AlignedGenomeBp",
        "QueryMappedPercent", "IncludedInTargetBreadth",
    })
    products: dict[tuple[str, str, int], dict[str, str]] = {}
    by_hitid: dict[str, list[tuple[str, str, int]]] = defaultdict(list)
    pair_counts: dict[tuple[str, str], Counter] = defaultdict(Counter)
    for row in product_rows:
        key = (row["HitID"], row["Scheme"], _integer(row["AmpID"], "AmpID"))
        if key[0] not in genomes or key[1] not in selected or not key[2] or key in products:
            raise ValueError(f"Invalid/duplicate individual product {key}")
        if compact and row["Pool"] != pools[key[1]]:
            raise ValueError(f"Compact individual product pool disagreement: {key}")
        state = row["AlignmentStatus"]
        if state not in _INDIVIDUAL_PRODUCT_STATES:
            raise ValueError(f"Unknown individual alignment status {state!r}")
        if any(row[field] not in {"YES", "NO"} for field in (
                "SizePass", "CoverageEligible", "IncludedInTargetBreadth")):
            raise ValueError(f"Invalid product selection flag for {key}")
        if (row["IncludedInTargetBreadth"] == "YES") != (state in _INDIVIDUAL_UNIQUE):
            raise ValueError(f"Alignment status and breadth inclusion disagree for {key}")
        eligible = (row["ProductClass"] == "TARGET" and row["SizePass"] == "YES"
                    and row["CoverageEligible"] == "YES")
        if (state != "NOT_EVALUATED") != eligible:
            raise ValueError(f"Original coverage eligibility conflicts with alignment status: {key}")
        if state in _INDIVIDUAL_UNIQUE:
            if row["Strand"] not in {"+", "-"}:
                raise ValueError(f"Invalid aligned strand for {key}")
            if _percentage(row["QueryMappedPercent"], f"query mapped {key}") is None:
                raise ValueError(f"Missing mapped-query percentage for {key}")
        products[key] = row
        by_hitid[key[0]].append(key)
        c = pair_counts[(key[0], key[1])]
        c["PredictedProducts"] += 1
        c["TargetProducts"] += int(row["ProductClass"] == "TARGET")
        c["EligibleTargets"] += int(eligible)
        c["UniqueCompleteQueries"] += int(state == "UNIQUE_COMPLETE_QUERY")
        c["UniquePartialQueries"] += int(state == "UNIQUE_PARTIAL_QUERY")
        c["AmbiguousAlignments"] += int(state == "AMBIGUOUS_ALIGNMENT")
        c["NoAlignments"] += int(state == "NO_ALIGNMENT")
    if summary.get("predicted_products") != len(products):
        raise ValueError("Individual product count conflicts with alignment summary")
    if compact and summary.get("alignment_status_counts") != dict(Counter(
        row["AlignmentStatus"] for row in products.values()
    )):
        raise ValueError("Compact individual product status counts disagree with alignment summary")

    # The BED names identify the originating product and its individual blocks;
    # draw those blocks, not just the outer span (which can include gaps).
    indexed_blocks: dict[tuple[str, str, int], dict[int, tuple[int, int]]] = defaultdict(dict)
    with paths["individual_mapping.bed"].open("r", encoding="utf-8-sig", newline="") as handle:
        for fields in csv.reader(handle, delimiter="\t"):
            if not fields:
                continue
            if len(fields) != 6:
                raise ValueError("Individual mapping BED must have six fields")
            hitid, start_raw, end_raw, name, _, strand = fields
            match = re.fullmatch(r"(.+)\|Amp_(\d+)\|block_(\d+)", name)
            if not match:
                raise ValueError(f"Invalid individual mapping block name: {name!r}")
            scheme, amp_id, index = match.group(1), int(match.group(2)), int(match.group(3))
            key = (hitid, scheme, amp_id)
            row = products.get(key)
            start, end = _integer(start_raw, "BED start"), _integer(end_raw, "BED end")
            if (row is None or row["IncludedInTargetBreadth"] != "YES"
                    or strand != row["Strand"] or not 0 <= start < end <= lengths.get(hitid, 0)
                    or index < 1 or index in indexed_blocks[key]):
                raise ValueError(f"Invalid or unmatched individual BED block: {name}")
            indexed_blocks[key][index] = (start, end)

    blocks: dict[tuple[str, str, int], list[tuple[int, int]]] = {}
    local: dict[str, list[tuple[int, int]]] = defaultdict(list)
    complete: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for key, row in products.items():
        numbered = indexed_blocks.get(key, {})
        if row["IncludedInTargetBreadth"] != "YES":
            if numbered:
                raise ValueError(f"An unassigned product contains BED coordinates: {key}")
            continue
        if not numbered or set(numbered) != set(range(1, len(numbered) + 1)):
            raise ValueError(f"Missing or non-consecutive individual alignment blocks: {key}")
        group = [numbered[index] for index in range(1, len(numbered) + 1)]
        if any(a[1] > b[0] for a, b in zip(group, group[1:])):
            raise ValueError(f"Individual product blocks overlap or are out of order: {key}")
        if (group[0][0] != _integer(row["GenomeStart0"], "aligned start")
                or group[-1][1] != _integer(row["GenomeEnd0"], "aligned end")
                or _local_block_bases(group) != _integer(row["AlignedGenomeBp"], "aligned bases")):
            raise ValueError(f"Product TSV and BED coordinate disagreement: {key}")
        blocks[key] = group
        local[key[0]].extend(group)
        if row["AlignmentStatus"] == "UNIQUE_COMPLETE_QUERY":
            complete[key[0]].extend(group)

    covered = {hitid: _merge_local_blocks(local[hitid]) for hitid in genomes}
    gaps = {hitid: _local_gap_blocks(covered[hitid], lengths[hitid]) for hitid in genomes}
    for hitid, row in genomes.items():
        total: Counter = Counter()
        for scheme in selected:
            total.update(pair_counts[(hitid, scheme)])
        for field in _INDIVIDUAL_COUNT_FIELDS:
            if compact:
                row[field] = str(total[field])
            if _integer(row[field], f"{hitid}/{field}") != total[field]:
                raise ValueError(f"Individual genome/product count disagreement: {hitid}/{field}")
        for bases, bp_field, pct_field in (
            (_local_block_bases(covered[hitid]), "UniqueAlignedTargetBp", "UniqueAlignedTargetBreadthPercent"),
            (_local_block_bases(complete[hitid]), "CompleteQueryAlignedTargetBp",
             "CompleteQueryAlignedTargetBreadthPercent"),
        ):
            if compact:
                row[bp_field] = str(bases)
                row[pct_field] = str(round(100 * bases / lengths[hitid], 4))
            actual = _percentage(row[pct_field], f"{hitid}/{pct_field}")
            if (_integer(row[bp_field], bp_field) != bases or actual is None
                    or abs(actual - 100 * bases / lengths[hitid]) > 0.00011):
                raise ValueError(f"Individual breadth differs from merged BED intervals: {hitid}")

    expected_pairs = {(hitid, scheme) for hitid in genomes for scheme in selected}
    if compact:
        statuses = {key: _individual_assay_state(pair_counts[key]) for key in expected_pairs}
        if summary.get("genome_assay_combinations") != len(expected_pairs):
            raise ValueError("Compact individual genome-by-assay count disagreement")
        if any(_digest(path) != digest for path, digest in input_hashes.items()):
            raise RuntimeError("Compact individual alignment inputs changed while being read")
        return IndividualData(selected, genomes, products, by_hitid, blocks, statuses,
                              covered, gaps, [summary_file, *paths.values()], compact=True,
                              input_sha256=input_hashes)
    assay_rows = _read_tsv(paths["individual_assay_summary.tsv"], {
        "HitID", "Scheme", "PredictedProducts", "TargetProducts", "EligibleTargets",
        "UniqueCompleteQueries", "UniquePartialQueries", "AmbiguousAlignments",
        "NoAlignments", "IndividualAlignmentStatus",
    })
    statuses: dict[tuple[str, str], str] = {}
    for row in assay_rows:
        key = (row["HitID"], row["Scheme"])
        if key not in expected_pairs or key in statuses:
            raise ValueError(f"Invalid individual assay summary row: {key}")
        c = pair_counts[key]
        for field in _INDIVIDUAL_COUNT_FIELDS:
            if _integer(row[field], field) != c[field]:
                raise ValueError(f"Individual assay/product count disagreement: {key}/{field}")
        state = _individual_assay_state(c)
        if row["IndividualAlignmentStatus"] != state:
            raise ValueError(f"Individual assay summary status disagreement: {key}")
        statuses[key] = state
    if set(statuses) != expected_pairs or summary.get("genome_assay_combinations") != len(expected_pairs):
        raise ValueError("Individual report lacks the complete genome-by-assay matrix")
    matrix = _read_tsv(paths["individual_assay_matrix.tsv"], {"HitID", *selected})
    seen: set[str] = set()
    for row in matrix:
        hitid = row["HitID"]
        if hitid not in genomes or hitid in seen:
            raise ValueError(f"Invalid individual matrix genome: {hitid}")
        seen.add(hitid)
        if any(row[scheme] != statuses[(hitid, scheme)] for scheme in selected):
            raise ValueError(f"Individual matrix differs from assay summary: {hitid}")
    if seen != set(genomes):
        raise ValueError("Individual matrix omits validation genomes")

    supplied_gaps: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for row in _read_tsv(paths["individual_uncovered_regions.tsv"],
                         {"HitID", "Start0", "End0", "Interpretation"}):
        hitid = row["HitID"]
        start, end = _integer(row["Start0"], "gap start"), _integer(row["End0"], "gap end")
        if (hitid not in genomes or not 0 <= start < end <= lengths[hitid]
                or row["Interpretation"] != "NOT_COVERED_BY_UNIQUE_ALIGNMENTS"):
            raise ValueError(f"Invalid individual gap for {hitid}")
        supplied_gaps[hitid].append((start, end))
    if any(sorted(supplied_gaps[hitid]) != gaps[hitid] for hitid in genomes):
        raise ValueError("Individual uncovered-region TSV differs from covered BED union")
    return IndividualData(
        selected, genomes, products, by_hitid, blocks, statuses, covered, gaps,
        [summary_file, *paths.values()],
    )


def _individual_assay_state(counts: Counter) -> str:
    return (
        "UNIQUE_COMPLETE_QUERY" if counts["UniqueCompleteQueries"] else
        "UNIQUE_PARTIAL_QUERY" if counts["UniquePartialQueries"] else
        "AMBIGUOUS_ALIGNMENT" if counts["AmbiguousAlignments"] else
        "NO_ALIGNMENT" if counts["EligibleTargets"] else
        "NO_ELIGIBLE_TARGET" if counts["TargetProducts"] else "NO_PREDICTED_TARGET"
    )


def _individual_genome_order(data: IndividualData, sort: str) -> list[str]:
    if sort == "length":
        return sorted(data.genomes, key=lambda hitid: (-int(data.genomes[hitid]["SequenceLengthBp"]), hitid))
    return sorted(data.genomes, key=_natural_key)


def _individual_lanes(data: IndividualData, hitid: str) -> list[tuple[str, tuple[str, str, int] | None]]:
    by_scheme: dict[str, list[tuple[str, str, int]]] = defaultdict(list)
    for key in data.by_hitid.get(hitid, []):
        by_scheme[key[1]].append(key)
    lanes = []
    for scheme in data.selected:
        keys = sorted(by_scheme[scheme], key=lambda key: key[2])
        if keys:
            lanes.extend((scheme, key) for key in keys)
        else:
            lanes.append((scheme, None))
    return lanes


def _individual_genome_figure(
    data: IndividualData, hitid: str, lanes: list[tuple[str, tuple[str, str, int] | None]],
    colors_by_scheme: dict[str, Any], part: int, parts: int,
) -> Any:
    plt, _, patches = _plot_library()
    from matplotlib.ticker import StrMethodFormatter
    from textwrap import fill

    row = data.genomes[hitid]
    length = int(row["SequenceLengthBp"])
    coverage_y = len(lanes) + 1
    fig, ax = plt.subplots(figsize=(13.5, max(4.6, 0.43 * len(lanes) + 3.0)))
    labels = ["Source FASTA"]
    ax.broken_barh([(0, length)], (-0.21, 0.42), facecolors="#64748b", linewidth=0)
    for y, (scheme, key) in enumerate(lanes, 1):
        ax.broken_barh([(0, length)], (y - 0.19, 0.38), facecolors="#eef0f3", linewidth=0)
        if key is None:
            labels.append(scheme)
            ax.text(length * 0.02, y, "No predicted product", va="center", color="#59616b", fontsize=9)
            continue
        product = data.products[key]
        state = product["AlignmentStatus"]
        label = f"{scheme} / Amp_{key[2]}"
        if state in _INDIVIDUAL_UNIQUE:
            label += f" ({product['Strand']})"
            group = data.blocks[key]
            ax.broken_barh([(start, end - start) for start, end in group],
                           (y - 0.24, 0.48), facecolors=colors_by_scheme[scheme],
                           edgecolors="#303840", linewidth=0.55,
                           hatch="///" if state == "UNIQUE_PARTIAL_QUERY" else None)
            text = f"{float(product['QueryMappedPercent']):.1f}% query mapped"
            # The text is positioned in the right margin rather than on top
            # of a colored block; this remains readable for short alignments.
            ax.text(1.015, y, text, transform=ax.get_yaxis_transform(),
                    ha="left", va="center", fontsize=8, color="#424a53", clip_on=False)
        else:
            note = _INDIVIDUAL_STATE_LABELS[state]
            ax.text(length * 0.02, y, note, va="center", color="#59616b", fontsize=9)
        labels.append(fill(label, width=36))
    labels.append("Union (all unique blocks)")
    ax.broken_barh([(0, length)], (coverage_y - 0.22, 0.44),
                   facecolors="#efc4c0", linewidth=0)
    if data.covered[hitid]:
        ax.broken_barh([(start, end - start) for start, end in data.covered[hitid]],
                       (coverage_y - 0.22, 0.44), facecolors="#257b67", linewidth=0)

    ax.set_xlim(0, length)
    ax.set_ylim(coverage_y + 0.65, -0.65)
    ax.set_yticks(range(coverage_y + 1), labels=labels, fontsize=9)
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax.set_xlabel("Position on the source genome (0-based coordinates; end exclusive)")
    ax.grid(axis="x", alpha=0.22)
    ax.set_axisbelow(True)
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_title(
        fill(f"Genome: {hitid}", 100)
        + f"\n{length:,} nt | {row['PredictedProducts']} predicted products | "
        + f"{float(row['UniqueAlignedTargetBreadthPercent']):.2f}% unique aligned breadth"
        + f" | {float(row['CompleteQueryAlignedTargetBreadthPercent']):.2f}% complete-query breadth"
        + (f" | Part {part}/{parts}" if parts > 1 else ""),
        loc="left", fontsize=11, pad=15,
    )
    handles = [
        patches.Patch(facecolor="#8093aa", edgecolor="#303840", label="Unique complete query"),
        patches.Patch(facecolor="#8093aa", edgecolor="#303840", hatch="///", label="Unique partial query"),
        patches.Patch(facecolor="#257b67", label="Union of unique alignment blocks"),
        patches.Patch(facecolor="#efc4c0", label="Not covered by unique blocks"),
    ]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.06),
               ncol=2, fontsize=8, frameon=False)
    fig.text(0.5, 0.022, "Predicted-product alignment only. No design consensus; no experimental sequencing reads.",
             ha="center", fontsize=8, color="#59616b")
    if len(lanes) > 9:
        fig.subplots_adjust(left=0.25, right=0.82, top=0.88, bottom=0.15)
    else:
        fig.subplots_adjust(left=0.25, right=0.82, top=0.81, bottom=0.26)
    return fig


def _individual_heatmaps(
    data: IndividualData, ordered: list[str], output: Path, *,
    page_size: int, formats: str, dpi: int,
) -> list[Path]:
    plt, colors, _ = _plot_library()
    cmap = colors.ListedColormap(_INDIVIDUAL_COLORS)
    indexed = {state: index for index, state in enumerate(_INDIVIDUAL_STATES)}
    saved: list[Path] = []
    count = (len(ordered) + page_size - 1) // page_size
    for page in range(count):
        subset = ordered[page * page_size:(page + 1) * page_size]
        matrix = [[indexed[data.statuses[(hitid, scheme)]] for scheme in data.selected] for hitid in subset]
        fig, ax = plt.subplots(figsize=(max(10, len(data.selected) * 0.85 + 5),
                                       max(4.8, len(subset) * 0.27 + 2.7)))
        image = ax.imshow(matrix, aspect="auto", interpolation="none", cmap=cmap,
                          vmin=-0.5, vmax=len(_INDIVIDUAL_STATES) - 0.5)
        ax.set_xticks(range(len(data.selected)), labels=data.selected, rotation=45, ha="right")
        ax.set_yticks(range(len(subset)), labels=subset, fontsize=7)
        ax.tick_params(length=0)
        ax.set_ylabel("Source genome HitID")
        ax.set_xlabel("Assay")
        ax.set_title(f"Individual predicted-product alignment status — page {page + 1}/{count}\n"
                     "No common reference; no alignment is not proof of PCR failure", fontsize=11)
        bar = fig.colorbar(image, ax=ax, ticks=range(len(_INDIVIDUAL_STATES)), fraction=0.04, pad=0.04)
        bar.ax.set_yticklabels([_INDIVIDUAL_STATE_LABELS[state] for state in _INDIVIDUAL_STATES], fontsize=8)
        fig.tight_layout()
        saved.extend(_save_plot(fig, output / f"individual_alignment_heatmap_{page + 1:03d}", formats, dpi))
    return saved


def render_individual_alignment(
    data: IndividualData, output: Path, *,
    page_size: int, dpi: int, formats: str, sort: str, individual_images: bool,
    summary_plots: bool = False,
) -> tuple[list[Path], Path, Path, int]:
    """Write a PDF with one independent local map per genome (paged if needed)."""
    plt, _, _ = _plot_library()
    from matplotlib.backends.backend_pdf import PdfPages

    ordered = _individual_genome_order(data, sort)
    cmap = plt.get_cmap("tab20")
    colors_by_scheme = {scheme: cmap(index % 20) for index, scheme in enumerate(data.selected)}
    pdf_file = output / "individual_genome_mapping.pdf"
    index_file = output / "individual_genome_index.tsv"
    images: list[Path] = []
    index_rows: list[list[object]] = []
    pages = 0
    if individual_images:
        (output / "individual_genomes").mkdir(exist_ok=True)
    with PdfPages(pdf_file, metadata={
        "Title": "TILED individual genome mapping",
        "Subject": "Local alignment of predicted products, separate genome coordinates",
    }) as pdf:
        for number, hitid in enumerate(ordered, 1):
            lanes = _individual_lanes(data, hitid)
            parts = (len(lanes) + 19) // 20
            first = pages + 1
            for part in range(parts):
                subset = lanes[part * 20:(part + 1) * 20]
                fig = _individual_genome_figure(data, hitid, subset, colors_by_scheme, part + 1, parts)
                pdf.savefig(fig, facecolor="white")
                pages += 1
                if individual_images:
                    stem = output / "individual_genomes" / f"genome_{number:04d}_part_{part + 1:03d}"
                    images.extend(_save_plot(fig, stem, formats, dpi))
                else:
                    plt.close(fig)
            row = data.genomes[hitid]
            index_rows.append([
                number, hitid, first, pages, row["SequenceLengthBp"], row["PredictedProducts"],
                row["UniqueAlignedTargetBreadthPercent"], row["CompleteQueryAlignedTargetBreadthPercent"],
            ])
    _write_tsv(index_file, [
        "GenomeNumber", "HitID", "FirstPDFPage", "LastPDFPage", "SequenceLengthBp",
        "PredictedProducts", "UniqueAlignedTargetBreadthPercent", "CompleteQueryAlignedTargetBreadthPercent",
    ], index_rows)
    plots = [pdf_file, *images]
    if not summary_plots:
        return plots, pdf_file, index_file, pages
    plots.extend(_individual_heatmaps(data, ordered, output, page_size=page_size, formats=formats, dpi=dpi))

    fig, ax = plt.subplots(figsize=(9, 5))
    breadths = [float(data.genomes[hitid]["UniqueAlignedTargetBreadthPercent"]) for hitid in ordered]
    complete = [float(data.genomes[hitid]["CompleteQueryAlignedTargetBreadthPercent"]) for hitid in ordered]
    ax.hist([breadths, complete], bins=20, range=(0, 100), histtype="step",
            linewidth=2, color=["#257b67", "#3979cc"],
            label=["All unique alignment blocks", "Complete-query alignment blocks"])
    ax.set_xlim(0, 100)
    ax.set_xlabel("Union of aligned blocks / supplied FASTA length (%)")
    ax.set_ylabel("Number of source genomes")
    ax.set_title(f"Individual predicted-product alignment breadth (N={len(ordered)})")
    ax.legend(frameon=False, fontsize=9)
    ax.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    plots.extend(_save_plot(fig, output / "individual_alignment_breadth_distribution", formats, dpi))
    return plots, pdf_file, index_file, pages


def run_tiled_visualization(
    validation_run: Path,
    *,
    mapping_dir: Path | None = None,
    multiplex_dir: Path | None = None,
    individual_dir: Path | None = None,
    individual_only: bool = False,
    individual_images: bool = False,
    output_dir: Path | None = None,
    page_size: int = 48,
    dpi: int = 180,
    formats: str = "png",
    sort: str = "length",
) -> dict[str, object]:
    """Build visual outputs for available TILED mapping / multiplex stages."""
    if not 1 <= page_size <= 300:
        raise ValueError("page_size must be between 1 and 300")
    if not 72 <= dpi <= 600:
        raise ValueError("dpi must be between 72 and 600")
    if formats not in {"png", "svg", "both"} or sort not in {"id", "length"}:
        raise ValueError("Invalid formats or sort option")

    run_dir = validation_run.expanduser().resolve()
    validation_file = run_dir / "validation_manifest.json"
    manifest = _read_json(validation_file)
    if str(manifest.get("parent_design", {}).get("mode", "")).lower() != "tiled":
        raise ValueError("This visualization module accepts TILED runs only")
    selected = manifest.get("selected_assays")
    if not isinstance(selected, list) or not selected or len(selected) != len(set(selected)):
        raise ValueError("Invalid selected assays in validation manifest")

    mapping_path = (mapping_dir or run_dir / "tiled_mapping").expanduser().resolve()
    multiplex_path = (multiplex_dir or run_dir / "tiled_multiplex").expanduser().resolve()
    individual_path = (individual_dir or run_dir / "tiled_individual_alignment").expanduser().resolve()
    default_output = "tiled_individual_visualization" if individual_only else "tiled_visualization"
    output = (output_dir or run_dir / default_output).expanduser().resolve()
    if output == run_dir or any(output == path or output.is_relative_to(path)
                                for path in (mapping_path, multiplex_path, individual_path)):
        raise ValueError("Visualization output must not overwrite upstream results")

    mapping_summary = mapping_path / "tiled_mapping_summary.json"
    multiplex_summary = multiplex_path / "tiled_multiplex_summary.json"
    individual_summary = individual_path / "individual_alignment_summary.json"
    if (individual_only or individual_dir is not None or individual_images) and not individual_summary.is_file():
        raise FileNotFoundError(f"No individual alignment report found: {individual_summary}")
    if not any(path.is_file() for path in (mapping_summary, multiplex_summary, individual_summary)):
        raise FileNotFoundError(
            "No TILED mapping, individual alignment or multiplex results found. "
            "Run the corresponding validation stage before visualization."
        )

    mapping = load_mapping(mapping_path, selected) if not individual_only and mapping_summary.is_file() else None
    multiplex = load_multiplex(multiplex_path, selected) if not individual_only and multiplex_summary.is_file() else None
    individual = (load_individual_alignment(individual_path, selected, validation_file)
                  if individual_summary.is_file() else None)
    individual_summary_plots = bool(individual and not individual_only and not individual.compact)
    if mapping and individual and (
        {hitid: int(row["SequenceLengthBp"]) for hitid, row in mapping.genomes.items()}
        != {hitid: int(row["SequenceLengthBp"]) for hitid, row in individual.genomes.items()}
    ):
        raise ValueError("Legacy and individual mapping results use different genome sets")
    compact_hashes = individual.input_sha256 if individual and individual.compact else None
    if compact_hashes and any(_digest(path) != digest for path, digest in compact_hashes.items()):
        raise RuntimeError("Compact individual alignment inputs changed before visualization")
    _plot_library()  # Fail before writing outputs if matplotlib is unavailable.
    if individual and output.exists():
        raise FileExistsError(f"Visualization output exists: {output}. Choose a fresh --output-dir.")
    output.mkdir(parents=True, exist_ok=individual is None)
    plots: list[Path] = []
    input_files: list[Path] = [validation_file]
    assay_summary: Path | None = None
    individual_pdf: Path | None = None
    individual_index: Path | None = None
    individual_pages = 0

    if mapping:
        input_files.extend(mapping.inputs)
        stats = _assay_statistics(mapping)
        assay_summary = output / "tiled_assay_recovery_summary.tsv"
        _write_tsv(assay_summary, ASSAY_SUMMARY_COLUMNS, [[
            row["scheme"], row["pool"], row["size"], row["start"], row["end"],
            row["total"], row["assessable"], row["recovered"], row["size_ok"],
            row["size_not_tested"], row["size_outside"], row["no_product"],
            row["unassessable"],
            "" if row["recovery_pct"] is None else row["recovery_pct"],
            "" if row["size_pct"] is None else row["size_pct"],
        ] for row in stats])
        plots.extend(_recovery_heatmaps(mapping, output, page_size=page_size,
                                        formats=formats, dpi=dpi, sort=sort))
        if mapping.alignment_executed:
            plots.extend(_assay_recovery_plot(stats, output, formats, dpi))
        plots.extend(_reference_design_plot(stats, mapping.alignment_executed,
                                            output, formats, dpi))
        plots.extend(_local_breadth_plot(mapping, output, formats, dpi))
        plots.extend(_reference_breadth_plot(mapping, output, formats, dpi))
        plots.extend(_gap_plot(mapping, output, formats, dpi))

    if multiplex:
        input_files.extend(multiplex.inputs)
        plots.extend(_pool_counts_plot(multiplex, output, formats, dpi))
        for pool_row in multiplex.pools:
            pool, experiment = pool_row["Pool"], pool_row["Experiment"]
            assays = sorted(pool_row["Assays"].split(","), key=_natural_key)
            for kind in ("amplicons", "dimers"):
                plots.extend(_interaction_heatmap(assays, multiplex.pairs, pool,
                                                   experiment, kind, output, formats, dpi))

    if individual:
        input_files.extend(individual.inputs)
        individual_plots, individual_pdf, individual_index, individual_pages = render_individual_alignment(
            individual, output, page_size=page_size, dpi=dpi, formats=formats, sort=sort,
            individual_images=individual_images,
            summary_plots=individual_summary_plots,
        )
        plots.extend(individual_plots)

    source_hashes = {str(path): _digest(path) for path in input_files}
    if compact_hashes and any(source_hashes.get(str(path)) != digest for path, digest in compact_hashes.items()):
        raise RuntimeError("Compact individual alignment inputs changed during visualization; no summary published")
    result: dict[str, object] = {
        "schema_version": 1,
        "stage": "tiled_visualization",
        "selected_assays": selected,
        "mapping_available": mapping is not None,
        "reference_alignment_executed": mapping.alignment_executed if mapping else False,
        "multiplex_available": multiplex is not None,
        "physical_pool_results": (
            sum(row["Experiment"] == "PHYSICAL_POOL" for row in multiplex.pools)
            if multiplex else 0
        ),
        "validation_sequences": len(individual.genomes) if individual else len(mapping.hitids) if mapping else None,
        "individual_alignment_available": individual is not None,
        "individual_reference_consensus_used": False if individual else None,
        "individual_report_pdf": str(individual_pdf) if individual_pdf else None,
        "individual_index_tsv": str(individual_index) if individual_index else None,
        "individual_report_pages": individual_pages,
        "individual_alignment_layout": ("compact" if individual.compact else "legacy") if individual else None,
        "individual_summary_plots": individual_summary_plots,
        "assay_summary_tsv": str(assay_summary) if assay_summary else None,
        "plot_files": [str(path) for path in plots],
        "source_sha256": source_hashes,
        "individual_output_sha256": (
            {path.name: _digest(path) for path in (individual_pdf, individual_index)}
            if individual_pdf and individual_index else {}
        ),
        "limitations": [
            "No PAF/reference alignment means NOT_ASSESSED, not PCR failure.",
            "MFEprimer local binding spans are not synthesized whole amplicons.",
            "Expected design intervals are not observed genome-wide sequencing breadth.",
            "Recovery percentages exclude reference-unassessable sequences.",
            "Pool interaction counts depend on MFEprimer search parameters.",
            "Unresolved cross-dimer counts appear as missing, not zero.",
            "ALL_POOLS_STRESS_TEST is not a physical pool.",
            "Individual maps contain only unique alignment blocks on their own source FASTA records.",
            "Individual breadth uses the supplied FASTA length; all unique blocks and complete-query blocks are reported separately.",
            "Unassigned or uncovered positions do not establish biological dropout.",
            "These are in-silico visualizations, not experimental PCR validation.",
        ],
    }
    summary_file = output / "tiled_visualization_summary.json"
    summary_file.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"TILED visualization: {len(plots)} plot file(s) in {output}")
    if individual_only:
        print("Reference mapping and multiplex plots: SKIPPED (individual-only)")
    else:
        print(f"Reference mapping: {'YES' if mapping and mapping.alignment_executed else 'NOT ASSESSED'}")
        print(f"Multiplex QC available: {'YES' if multiplex else 'NO'}")
    if individual_pdf:
        print(f"Individual genome report: {len(individual.genomes)} genomes, {individual_pages} PDF pages")
        print(f"Individual PDF: {individual_pdf}")
    return {"summary": summary_file, "plots": plots, "assay_summary": assay_summary,
            "individual_pdf": individual_pdf, "individual_index": individual_index}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--validation-run", type=Path, required=True,
                        help="Completed results/<project>/validation/<run_id> directory")
    parser.add_argument("--mapping-dir", type=Path, default=None)
    parser.add_argument("--multiplex-dir", type=Path, default=None)
    parser.add_argument("--individual-dir", type=Path, default=None,
                        help="Completed individual alignment output (default: run/tiled_individual_alignment)")
    parser.add_argument("--individual-only", action="store_true",
                        help="One multipage local-genome PDF and its index; no duplicate heatmaps, reference or multiplex figures")
    parser.add_argument("--individual-images", action="store_true",
                        help="Also export each individual PDF page as PNG/SVG according to --format")
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument("--page-size", type=int, default=48,
                        help="Number of validation sequences per recovery heatmap (default 48)")
    parser.add_argument("--dpi", type=int, default=180)
    parser.add_argument("--format", dest="formats", choices=("png", "svg", "both"),
                        default="png")
    parser.add_argument("--sort", choices=("length", "id"), default="length")
    args = parser.parse_args(argv)
    try:
        run_tiled_visualization(
            args.validation_run, mapping_dir=args.mapping_dir,
            multiplex_dir=args.multiplex_dir, individual_dir=args.individual_dir,
            individual_only=args.individual_only, individual_images=args.individual_images,
            output_dir=args.output_dir, page_size=args.page_size, dpi=args.dpi, formats=args.formats,
            sort=args.sort,
        )
    except (OSError, ValueError, RuntimeError, KeyError, json.JSONDecodeError) as error:
        parser.exit(1, f"ERROR: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
