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


def run_tiled_visualization(
    validation_run: Path,
    *,
    mapping_dir: Path | None = None,
    multiplex_dir: Path | None = None,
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
    output = (output_dir or run_dir / "tiled_visualization").expanduser().resolve()
    if output in {mapping_path, multiplex_path}:
        raise ValueError("Visualization output must not overwrite upstream results")

    mapping_summary = mapping_path / "tiled_mapping_summary.json"
    multiplex_summary = multiplex_path / "tiled_multiplex_summary.json"
    if not mapping_summary.is_file() and not multiplex_summary.is_file():
        raise FileNotFoundError(
            "No TILED mapping or multiplex results found. Run tiled_mapping.py "
            "and/or tiled_multiplex.py before this visualization stage."
        )

    mapping = load_mapping(mapping_path, selected) if mapping_summary.is_file() else None
    multiplex = load_multiplex(multiplex_path, selected) if multiplex_summary.is_file() else None
    _plot_library()  # Fail before writing outputs if matplotlib is unavailable.
    output.mkdir(parents=True, exist_ok=True)
    plots: list[Path] = []
    input_files: list[Path] = [validation_file]
    assay_summary: Path | None = None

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
        "validation_sequences": len(mapping.hitids) if mapping else None,
        "assay_summary_tsv": str(assay_summary) if assay_summary else None,
        "plot_files": [str(path) for path in plots],
        "source_sha256": {str(path): _digest(path) for path in input_files},
        "limitations": [
            "No PAF/reference alignment means NOT_ASSESSED, not PCR failure.",
            "MFEprimer local binding spans are not synthesized whole amplicons.",
            "Expected design intervals are not observed genome-wide sequencing breadth.",
            "Recovery percentages exclude reference-unassessable sequences.",
            "Pool interaction counts depend on MFEprimer search parameters.",
            "Unresolved cross-dimer counts appear as missing, not zero.",
            "ALL_POOLS_STRESS_TEST is not a physical pool.",
            "These are in-silico visualizations, not experimental PCR validation.",
        ],
    }
    summary_file = output / "tiled_visualization_summary.json"
    summary_file.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"TILED visualization: {len(plots)} plot file(s) in {output}")
    print(f"Reference mapping: {'YES' if mapping and mapping.alignment_executed else 'NOT ASSESSED'}")
    print(f"Multiplex QC available: {'YES' if multiplex else 'NO'}")
    return {"summary": summary_file, "plots": plots, "assay_summary": assay_summary}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--validation-run", type=Path, required=True,
                        help="Completed results/<project>/validation/<run_id> directory")
    parser.add_argument("--mapping-dir", type=Path, default=None)
    parser.add_argument("--multiplex-dir", type=Path, default=None)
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
            multiplex_dir=args.multiplex_dir, output_dir=args.output_dir,
            page_size=args.page_size, dpi=args.dpi, formats=args.formats,
            sort=args.sort,
        )
    except (OSError, ValueError, RuntimeError, KeyError, json.JSONDecodeError) as error:
        parser.exit(1, f"ERROR: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
