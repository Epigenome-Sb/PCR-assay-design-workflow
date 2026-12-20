
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aymane Faham
"""Probe IUPAC-variant statistics and terminal summaries for Workflow 02.

Each concrete VarVAMP probe variant is evaluated separately against PCR
products extracted by MFEprimer3. Statistics are reported at both amplicon
and unique-HitID levels, without confusing predicted sequence binding with
experimental qPCR performance.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

from . import run_management as _run_management
from .fasta import read_fasta


_FULL_LENGTH_CATEGORIES = (
    "0_MISMATCH",
    "1_MISMATCH",
    "2_MISMATCHES",
    "GE3_MISMATCHES",
)

_PROBE_CATEGORIES = (
    *_FULL_LENGTH_CATEGORIES,
    "PARTIAL_ONLY",
    "NO_HIT",
)

_STATS_COLUMNS = [
    "QueryVariant",
    "ConcreteSequence",
    "TargetAmplicons",
    "AmpliconExact0Mismatch",
    "AmpliconOneMismatch",
    "AmpliconTwoMismatches",
    "AmpliconGE3Mismatches",
    "AmpliconPartialOnly",
    "AmpliconNoHit",
    "AmpliconFullLengthSite",
    "PCRPositiveHitIDs",
    "Exact0Mismatch",
    "OneMismatch",
    "TwoMismatches",
    "GE3Mismatches",
    "PartialOnly",
    "NoHit",
    "FullLengthSite",
    "ExactPercentPCRPositive",
    "LE1MismatchPercentPCRPositive",
    "LE2MismatchPercentPCRPositive",
    "FullLengthPercentPCRPositive",
]


def _best_variant_amp_result(
    hits: list[dict[str, object]],
    amp_id: int,
) -> dict[str, object]:
    """Choose the best BLAST result for one probe variant and one PCR product.

    A full-length, ungapped site is preferred over partial or gapped HSPs.
    No HSP remains an explicit NO_HIT category.
    """
    full_hits = [
        hit for hit in hits
        if str(hit["FullLengthUngapped"]) == "YES"
    ]

    if full_hits:
        best = min(
            full_hits,
            key=lambda hit: (
                int(hit["mismatch"]),
                -float(hit["pident"]),
                -float(hit["bitscore"]),
                float(hit["evalue"]),
            ),
        )
        return {
            "category": str(best["BlastCategory"]),
            "mismatches": int(best["mismatch"]),
            "alignment_length": int(best["length"]),
            "bitscore": float(best["bitscore"]),
            "amp_id": amp_id,
        }

    if hits:
        best = min(
            hits,
            key=lambda hit: (
                -int(hit["length"]),
                int(hit["mismatch"]),
                -float(hit["bitscore"]),
                float(hit["evalue"]),
            ),
        )
        return {
            "category": "PARTIAL_ONLY",
            "mismatches": int(best["mismatch"]),
            "alignment_length": int(best["length"]),
            "bitscore": float(best["bitscore"]),
            "amp_id": amp_id,
        }

    return {
        "category": "NO_HIT",
        "mismatches": 999999,
        "alignment_length": 0,
        "bitscore": 0.0,
        "amp_id": amp_id,
    }


def _result_rank(
    result: dict[str, object],
    category_rank: dict[str, int],
) -> tuple[int, int, int, float, int]:
    """Select one best amplicon per HitID, never counting the same genome twice."""
    return (
        category_rank[str(result["category"])],
        int(result["mismatches"]),
        -int(result["alignment_length"]),
        -float(result["bitscore"]),
        int(result["amp_id"]),
    )


def _percentage(numerator: int, denominator: int) -> float:
    return 100.0 * numerator / denominator if denominator else 0.0


def summarize_probe_variants(
    query_file: Path,
    raw_hits: list[dict[str, object]],
    valid_rows: list[dict[str, object]],
    probe_length: int,
    scheme_dir: Path,
    category_rank: dict[str, int],
) -> dict[str, object]:
    """
    Analyse every concrete IUPAC-expanded probe variant independently.

    Each variant is evaluated against every retained MFEprimer amplicon.
    When one HitID has multiple amplicons, only its best result for that
    particular probe variant contributes to its unique-HitID statistics.

    The TSV matrix also contains BestAcrossAllVariants, useful for evaluating
    the ensemble of sequences represented by one degenerate VarVAMP probe.
    This is not an experimental probe sensitivity/specificity measurement.
    """
    if probe_length <= 0:
        raise ValueError("Probe length must be greater than zero.")

    if not set(_PROBE_CATEGORIES).issubset(category_rank):
        missing = sorted(set(_PROBE_CATEGORIES) - category_rank.keys())
        raise ValueError("Missing probe BLAST category ranks: " + ", ".join(missing))

    query_records = read_fasta(query_file)
    variant_ids = [header for header, _ in query_records]

    if len(variant_ids) != len(set(variant_ids)):
        raise ValueError("Duplicate concrete probe variant identifiers.")

    if any(len(sequence) != probe_length for _, sequence in query_records):
        raise ValueError(
            "One or more concrete probe variants differ from the "
            f"original probe length ({probe_length} nt)."
        )

    variants = [
        {"query_id": header, "sequence": sequence}
        for header, sequence in query_records
    ]
    known_variants = set(variant_ids)

    valid_by_ampid: dict[int, dict[str, object]] = {}
    ampids_by_hitid: dict[str, list[int]] = {}
    pcr_positive_hitids: list[str] = []

    for row in valid_rows:
        amp_id = int(row["AmpID"])
        hit_id = str(row["HitID"]).strip()
        if amp_id in valid_by_ampid:
            raise ValueError(
                f"Duplicate MFEprimer AmpID {amp_id} in retained PCR products."
            )
        if amp_id <= 0 or not hit_id or int(row["Size"]) <= 0:
            raise ValueError(f"Invalid retained PCR product AmpID={amp_id}.")

        valid_by_ampid[amp_id] = row
        if hit_id not in ampids_by_hitid:
            ampids_by_hitid[hit_id] = []
            pcr_positive_hitids.append(hit_id)
        ampids_by_hitid[hit_id].append(amp_id)

    # The previous BLAST classification step marks each raw HSP with
    # FullLengthUngapped and BlastCategory. Refuse incomplete/unrecognized
    # results rather than silently counting them as missing probe sites.
    hits_by_variant_amp: dict[
        tuple[str, int],
        list[dict[str, object]],
    ] = {}

    for hit in raw_hits:
        query_id = str(hit["qseqid"])
        if query_id not in known_variants:
            raise ValueError(f"Unknown BLAST probe variant: {query_id!r}.")

        if hit.get("AmpID") is None:
            raise ValueError(
                f"BLAST subject {hit.get('sseqid')!r} has no valid AmpID."
            )

        amp_id = int(hit["AmpID"])
        if amp_id not in valid_by_ampid:
            raise ValueError(
                f"BLAST subject AmpID={amp_id} is not a retained PCR product."
            )

        status = str(hit.get("FullLengthUngapped", ""))
        category = str(hit.get("BlastCategory", ""))
        if status not in {"YES", "NO"}:
            raise ValueError(
                f"Missing/invalid FullLengthUngapped for AmpID={amp_id}."
            )
        if status == "YES" and category not in _FULL_LENGTH_CATEGORIES:
            raise ValueError(
                f"Inconsistent full-length BLAST category {category!r} "
                f"for AmpID={amp_id}."
            )
        if status == "NO" and category not in {"PARTIAL_OR_GAPPED", "PARTIAL_ONLY"}:
            raise ValueError(
                f"Inconsistent partial BLAST category {category!r} "
                f"for AmpID={amp_id}."
            )

        hits_by_variant_amp.setdefault((query_id, amp_id), []).append(hit)

    # Cache each pair so the same raw HSPs are not sorted/reinterpreted
    # repeatedly when calculating amplicon and HitID statistics.
    best_by_variant_amp = {
        (query_id, amp_id): _best_variant_amp_result(
            hits_by_variant_amp.get((query_id, amp_id), []),
            amp_id,
        )
        for query_id in variant_ids
        for amp_id in valid_by_ampid
    }

    matrix: dict[str, dict[str, str]] = {
        hit_id: {} for hit_id in pcr_positive_hitids
    }
    stats_rows: list[dict[str, object]] = []

    for variant in variants:
        query_id = str(variant["query_id"])
        sequence = str(variant["sequence"])

        # Count every PCR-positive HitID exactly once for this variant,
        # even if it produced several MFEprimer amplicons.
        counts = {category: 0 for category in _PROBE_CATEGORIES}

        for hit_id in pcr_positive_hitids:
            per_amp_results = [
                best_by_variant_amp[(query_id, amp_id)]
                for amp_id in ampids_by_hitid[hit_id]
            ]
            best = min(
                per_amp_results,
                key=lambda result: _result_rank(result, category_rank),
            )
            category = str(best["category"])
            counts[category] += 1
            matrix[hit_id][query_id] = category

        # Independently count each technical amplicon selected for BLAST.
        amplicon_counts = {
            category: 0 for category in _PROBE_CATEGORIES
        }
        for row in valid_rows:
            amp_id = int(row["AmpID"])
            best = best_by_variant_amp[(query_id, amp_id)]
            amplicon_counts[str(best["category"])] += 1

        full_length = sum(counts[key] for key in _FULL_LENGTH_CATEGORIES)
        amplicon_full_length = sum(
            amplicon_counts[key] for key in _FULL_LENGTH_CATEGORIES
        )
        denominator = len(pcr_positive_hitids)

        stats_rows.append(
            {
                "QueryVariant": query_id,
                "ConcreteSequence": sequence,

                # Historical output names retained for compatibility.
                # TargetAmplicons means selected PCR products; the caller
                # controls whether SELF_PRIMING products were also retained.
                "TargetAmplicons": len(valid_rows),
                "AmpliconExact0Mismatch": amplicon_counts["0_MISMATCH"],
                "AmpliconOneMismatch": amplicon_counts["1_MISMATCH"],
                "AmpliconTwoMismatches": amplicon_counts["2_MISMATCHES"],
                "AmpliconGE3Mismatches": amplicon_counts["GE3_MISMATCHES"],
                "AmpliconPartialOnly": amplicon_counts["PARTIAL_ONLY"],
                "AmpliconNoHit": amplicon_counts["NO_HIT"],
                "AmpliconFullLengthSite": amplicon_full_length,

                "PCRPositiveHitIDs": denominator,
                "Exact0Mismatch": counts["0_MISMATCH"],
                "OneMismatch": counts["1_MISMATCH"],
                "TwoMismatches": counts["2_MISMATCHES"],
                "GE3Mismatches": counts["GE3_MISMATCHES"],
                "PartialOnly": counts["PARTIAL_ONLY"],
                "NoHit": counts["NO_HIT"],
                "FullLengthSite": full_length,
                "ExactPercentPCRPositive": _percentage(
                    counts["0_MISMATCH"], denominator
                ),
                "LE1MismatchPercentPCRPositive": _percentage(
                    counts["0_MISMATCH"] + counts["1_MISMATCH"],
                    denominator,
                ),
                "LE2MismatchPercentPCRPositive": _percentage(
                    counts["0_MISMATCH"]
                    + counts["1_MISMATCH"]
                    + counts["2_MISMATCHES"],
                    denominator,
                ),
                "FullLengthPercentPCRPositive": _percentage(
                    full_length, denominator
                ),
            }
        )

    scheme_dir.mkdir(parents=True, exist_ok=True)
    stats_file = scheme_dir / "probe_variant_statistics.tsv"
    matrix_file = scheme_dir / "probe_variant_hitid_matrix.tsv"

    with stats_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=_STATS_COLUMNS,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(stats_rows)

    with matrix_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["HitID", *variant_ids, "BestAcrossAllVariants"])

        for hit_id in pcr_positive_hitids:
            categories = [
                matrix[hit_id][variant_id] for variant_id in variant_ids
            ]
            best_category = min(
                categories,
                key=lambda category: category_rank[category],
            )
            writer.writerow([hit_id, *categories, best_category])

    # Show one result per variant in verbose terminal output.
    if _run_management.VERBOSE and len(stats_rows) > 1:
        print("\nConcrete probe variant statistics — unique PCR-positive HitIDs")
        print(
            f"{'Variant':<25} {'Sequence':<{probe_length + 2}} "
            f"{'Exact':>6} {'1MM':>6} {'2MM':>6} "
            f"{'>=3':>6} {'Partial':>8} {'No hit':>7} {'Full-site':>10}"
        )
        print(
            "-" * (
                25 + probe_length + 2
                + 6 + 6 + 6 + 6 + 8 + 7 + 6 + 8
            )
        )
        for row in stats_rows:
            print(
                f"{str(row['QueryVariant']):<25} "
                f"{str(row['ConcreteSequence']):<{probe_length + 2}} "
                f"{int(row['Exact0Mismatch']):6d} "
                f"{int(row['OneMismatch']):6d} "
                f"{int(row['TwoMismatches']):6d} "
                f"{int(row['GE3Mismatches']):6d} "
                f"{int(row['PartialOnly']):8d} "
                f"{int(row['NoHit']):7d} "
                f"{int(row['FullLengthSite']):6d}"
            )

        print(
            "\nNote: each row represents one concrete IUPAC probe variant. "
            "Coverage denominators are unique PCR-positive HitIDs."
        )

    return {
        "stats_rows": stats_rows,
        "stats_file": stats_file,
        "matrix_file": matrix_file,
    }


def short_probe_variant_label(query_id: str) -> str:
    """Convert scheme_PROBE_variant_N to a compact terminal label vN."""
    match = re.search(r"_variant_(\d+)$", query_id)
    if match:
        return f"v{match.group(1)}"
    return query_id


def print_probe_variant_amplicon_table(
    scheme: str,
    probe: str,
    stats_file: Path,
    retained_amplicons: int,
) -> None:
    """Display concrete probe versions and matches for PCR amplicons.

    The original column names are preserved for compatibility. The value
    TargetAmplicons represents products selected by the upstream PCR filter,
    which may include SELF_PRIMING if that option was explicitly chosen.
    """
    if not stats_file.is_file():
        print(f"\nProbe variant statistics unavailable for {scheme}.")
        return

    with stats_file.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    print(f"\nProbe variants — {scheme}")
    print("=" * (18 + len(scheme)))
    print(f"Original IUPAC probe      : {probe}")
    print(f"Retained PCR amplicons    : {retained_amplicons}")
    print(f"Concrete probe variants   : {len(rows)}")

    print("\nConcrete sequences")
    print("------------------")
    print(f"{'Var':<5} Sequence")
    print("-" * max(38, len(probe) + 8))
    for row in rows:
        label = short_probe_variant_label(str(row["QueryVariant"]))
        print(f"{label:<5} {row['ConcreteSequence']}")

    print("\nMatches among retained PCR amplicons")
    print("------------------------------------")
    print(
        f"{'Var':<5} {'Exact':>6} {'1MM':>5} {'<=1':>5} "
        f"{'2MM':>5} {'<=2':>5} {'>=3':>5} {'Part':>5} "
        f"{'NoHit':>6} {'Full-site':>9}"
    )
    print("-" * 64)

    for row in rows:
        label = short_probe_variant_label(str(row["QueryVariant"]))
        exact = int(row["AmpliconExact0Mismatch"])
        mm1 = int(row["AmpliconOneMismatch"])
        mm2 = int(row["AmpliconTwoMismatches"])
        mm3 = int(row["AmpliconGE3Mismatches"])
        partial = int(row["AmpliconPartialOnly"])
        no_hit = int(row["AmpliconNoHit"])
        full = int(row["AmpliconFullLengthSite"])

        print(
            f"{label:<5} {exact:>6} {mm1:>5} {exact + mm1:>5} "
            f"{mm2:>5} {exact + mm1 + mm2:>5} {mm3:>5} "
            f"{partial:>5} {no_hit:>6} {full:>9}"
        )

    print(
        f"\nDenominator for every row above: {retained_amplicons} retained "
        "PCR amplicons."
    )
    print(
        "Exact/1MM/2MM are mutually exclusive categories; "
        "<=1 and <=2 are cumulative counts."
    )
    print(
        "Coverage across the complete validation database is calculated "
        "separately from unique HitIDs to avoid double-counting genomes."
    )
