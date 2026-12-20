
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aymane Faham
"""Summarize qPCR probe BLAST matches and coverage without changing the assays.

BLAST is performed against the MFEprimer-extracted PCR products, not directly
against the complete validation genomes. Reported subject positions therefore
refer to the PCR product. No biological PASS/FAIL or probe optimization is made.
"""

from __future__ import annotations

import csv
from pathlib import Path

from . import run_management as _run_management
from .fasta import read_fasta
from .probe_alignment import (
    classify_full_length_probe_hit,
    write_probe_blast_alignment_reports,
)
from .probe_blast import read_probe_blast_raw, run_probe_blast
from .probe_variants import summarize_probe_variants
from .run_management import compact_path, section


_CATEGORY_RANK = {
    "0_MISMATCH": 0,
    "1_MISMATCH": 1,
    "2_MISMATCHES": 2,
    "GE3_MISMATCHES": 3,
    "PARTIAL_ONLY": 4,
    "NO_HIT": 5,
}

_SUMMARY_COLUMNS = [
    "AmpID", "HitID", "AmpliconSize", "BlastCategory", "FullLengthUngapped",
    "QueryVariant", "PercentIdentity", "AlignmentLength", "Mismatches",
    "GapOpenings", "QueryStart", "QueryEnd", "SubjectStart", "SubjectEnd",
    "Evalue", "BitScore", "QueryAligned", "SubjectAligned", "RawHSPCount",
]


def _check_amplicon_rows(valid_rows: list[dict[str, object]]) -> dict[int, dict[str, object]]:
    """Avoid silent dict overwrites when duplicate PCR amplicon IDs are supplied."""
    valid_by_ampid: dict[int, dict[str, object]] = {}
    for row in valid_rows:
        amp_id = int(row["AmpID"])
        if amp_id in valid_by_ampid:
            raise ValueError(
                f"Duplicate MFEprimer AmpID {amp_id} in retained PCR products. "
                "Each amplicon must have a unique ID within its assay."
            )
        if amp_id <= 0 or not str(row["HitID"]).strip() or int(row["Size"]) <= 0:
            raise ValueError(f"Invalid retained PCR product metadata for AmpID {amp_id}.")
        valid_by_ampid[amp_id] = row
    return valid_by_ampid


def _full_hit_rank(hit: dict[str, object]) -> tuple[float, ...]:
    """Prefer fewer mismatches, then stronger BLAST evidence."""
    return (
        int(hit["mismatch"]),
        -float(hit["pident"]),
        -float(hit["bitscore"]),
        float(hit["evalue"]),
    )


def _partial_hit_rank(hit: dict[str, object]) -> tuple[float, ...]:
    return (
        -int(hit["length"]),
        int(hit["mismatch"]),
        -float(hit["bitscore"]),
        float(hit["evalue"]),
    )


def _summarize_selected_hsp(
    amp_id: int,
    source: dict[str, object],
    hits: list[dict[str, object]],
) -> dict[str, object]:
    """Select the best reported HSP, retaining NO_HIT as an explicit result."""
    full_hits = [hit for hit in hits if hit.get("FullLengthUngapped") == "YES"]
    if full_hits:
        best = min(full_hits, key=_full_hit_rank)
        category = str(best["BlastCategory"])
    elif hits:
        best = min(hits, key=_partial_hit_rank)
        category = "PARTIAL_ONLY"
    else:
        best = None
        category = "NO_HIT"

    common = {
        "AmpID": amp_id,
        "HitID": str(source["HitID"]),
        "AmpliconSize": int(source["Size"]),
        "BlastCategory": category,
        "RawHSPCount": len(hits),
    }
    if best is None:
        return {
            **common,
            "FullLengthUngapped": "NO",
            "QueryVariant": "",
            "PercentIdentity": "",
            "AlignmentLength": "",
            "Mismatches": "",
            "GapOpenings": "",
            "QueryStart": "",
            "QueryEnd": "",
            "SubjectStart": "",
            "SubjectEnd": "",
            "Evalue": "",
            "BitScore": "",
            "QueryAligned": "",
            "SubjectAligned": "",
        }
    return {
        **common,
        "FullLengthUngapped": str(best.get("FullLengthUngapped", "NO")),
        "QueryVariant": str(best["qseqid"]),
        "PercentIdentity": float(best["pident"]),
        "AlignmentLength": int(best["length"]),
        "Mismatches": int(best["mismatch"]),
        "GapOpenings": int(best["gapopen"]),
        "QueryStart": int(best["qstart"]),
        "QueryEnd": int(best["qend"]),
        "SubjectStart": int(best["sstart"]),
        "SubjectEnd": int(best["send"]),
        "Evalue": float(best["evalue"]),
        "BitScore": float(best["bitscore"]),
        "QueryAligned": str(best["qseq"]),
        "SubjectAligned": str(best["sseq"]),
    }


def _hitid_row_rank(row: dict[str, object]) -> tuple[float, ...]:
    """Choose the best amplicon for a HitID without double-counting genomes."""
    return (
        _CATEGORY_RANK[str(row["BlastCategory"])],
        int(row["Mismatches"]) if row["Mismatches"] != "" else 999999,
        -int(row["AlignmentLength"]) if row["AlignmentLength"] != "" else 0,
        -float(row["BitScore"]) if row["BitScore"] != "" else 0.0,
        int(row["AmpID"]),
    )


def _write_summary_table(
    output_file: Path,
    rows: list[dict[str, object]],
) -> None:
    with output_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=_SUMMARY_COLUMNS, delimiter="\t", extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def summarize_probe_blast(
    scheme: str,
    probe: str,
    raw_file: Path,
    query_file: Path,
    concrete_query_count: int,
    valid_rows: list[dict[str, object]],
    scheme_dir: Path,
    total_target_sequences: int,
) -> dict[str, object]:
    """Generate BLAST-only qPCR probe summaries, without assay redesign.

    Per-amplicon counts are technical product counts; unique-HitID counts are
    biological-sequence counts. Full-length ungapped BLAST hits demonstrate
    sequence complementarity under search criteria, not in-vitro performance.
    """
    probe_length = len(probe)
    if probe_length == 0:
        raise ValueError("An original VarVAMP probe sequence is required.")
    if total_target_sequences <= 0:
        raise ValueError("Total validation sequence count must be positive.")
    if concrete_query_count < 1:
        raise ValueError("At least one concrete BLAST probe variant is required.")

    # The generated BLAST query FASTA contains the concrete IUPAC expansions.
    # Its identifiers must be unique, and each query must match the original
    # probe length, without silently treating an unknown query as an assay.
    query_records = read_fasta(query_file)
    query_ids = {name for name, _ in query_records}
    if len(query_records) != concrete_query_count:
        raise ValueError(
            f"Expected {concrete_query_count} probe variants, "
            f"but {len(query_records)} were found in {query_file}."
        )
    if any(len(sequence) != probe_length for _, sequence in query_records):
        raise ValueError("Concrete probe variant length differs from the original probe.")

    valid_by_ampid = _check_amplicon_rows(valid_rows)
    non_target_classes = sorted({
        str(row.get("ProductClass", "TARGET"))
        for row in valid_rows
        if str(row.get("ProductClass", "TARGET")) != "TARGET"
    })
    scheme_dir.mkdir(parents=True, exist_ok=True)
    raw_hits = read_probe_blast_raw(raw_file)
    hits_by_ampid: dict[int, list[dict[str, object]]] = {}

    for hit in raw_hits:
        query_id = str(hit["qseqid"])
        if query_id not in query_ids:
            raise ValueError(f"Unknown BLAST query variant: {query_id!r}.")
        amp_id = hit.get("AmpID")
        if amp_id is None or int(amp_id) not in valid_by_ampid:
            raise ValueError(
                f"BLAST subject {hit.get('sseqid')!r} does not match a "
                "retained MFEprimer AmpID."
            )
        amp_id = int(amp_id)
        amp_size = int(valid_by_ampid[amp_id]["Size"])
        subject_start, subject_end = int(hit["sstart"]), int(hit["send"])
        if not (1 <= subject_start <= amp_size and 1 <= subject_end <= amp_size):
            raise ValueError(
                f"BLAST subject coordinates {subject_start}..{subject_end} "
                f"are outside PCR amplicon Amp_{amp_id} ({amp_size} bp)."
            )

        full_length, category = classify_full_length_probe_hit(hit, probe_length)
        hit["FullLengthUngapped"] = "YES" if full_length else "NO"
        hit["BlastCategory"] = category
        hits_by_ampid.setdefault(amp_id, []).append(hit)

    # This module mutates each BLAST hit with the classification needed by the
    # existing per-variant module; keep that data contract intact.
    variant_analysis = summarize_probe_variants(
        query_file,
        raw_hits,
        valid_rows,
        probe_length,
        scheme_dir,
        _CATEGORY_RANK,
    )

    amplicon_summary = [
        _summarize_selected_hsp(amp_id, source, hits_by_ampid.get(amp_id, []))
        for amp_id, source in sorted(valid_by_ampid.items())
    ]

    hitid_best: dict[str, dict[str, object]] = {}
    for row in amplicon_summary:
        hit_id = str(row["HitID"])
        if hit_id not in hitid_best or _hitid_row_rank(row) < _hitid_row_rank(hitid_best[hit_id]):
            hitid_best[hit_id] = row
    hitid_summary = sorted(hitid_best.values(), key=lambda row: str(row["HitID"]))

    # Preserve the original three-file interface of probe_alignment.py.
    (alignment_amplicon_file, alignment_hitid_file, mismatch_positions_file) = (
        write_probe_blast_alignment_reports(amplicon_summary, hitid_summary, scheme_dir)
    )

    counts = {category: 0 for category in _CATEGORY_RANK}
    for row in hitid_summary:
        counts[str(row["BlastCategory"])] += 1

    amplicon_counts = {category: 0 for category in _CATEGORY_RANK}
    for row in amplicon_summary:
        amplicon_counts[str(row["BlastCategory"])] += 1

    full_length_amplicons = sum(
        amplicon_counts[name]
        for name in ("0_MISMATCH", "1_MISMATCH", "2_MISMATCHES", "GE3_MISMATCHES")
    )
    full_length_hitids = sum(
        counts[name]
        for name in ("0_MISMATCH", "1_MISMATCH", "2_MISMATCHES", "GE3_MISMATCHES")
    )
    exact_probe_amplicons = amplicon_counts["0_MISMATCH"]
    exact_probe_hitids = counts["0_MISMATCH"]
    pcr_positive_hitids = len(hitid_summary)
    if pcr_positive_hitids > total_target_sequences:
        raise ValueError(
            "The number of PCR-positive HitIDs exceeds the validation database size. "
            "Check the input database and HitID identity rules."
        )
    total_valid_amplicons = len(amplicon_summary)

    amplicon_file = scheme_dir / "probe_blast_amplicon_summary.tsv"
    hitid_file = scheme_dir / "probe_blast_hitid_summary.tsv"
    summary_file = scheme_dir / "probe_blast_summary.txt"
    _write_summary_table(amplicon_file, amplicon_summary)
    _write_summary_table(hitid_file, hitid_summary)

    def _pct(value: int, total: int) -> float:
        return 100.0 * value / total if total else 0.0

    summary_lines = [
        f"BLAST probe summary — {scheme}",
        "=" * (22 + len(scheme)),
        "",
        f"Original VarVAMP probe: {probe}",
        f"Probe length: {probe_length} nt",
        f"Concrete BLAST query variants: {concrete_query_count}",
        f"Retained MFEprimer amplicons: {len(valid_rows)}",
        f"Unique PCR-positive HitIDs: {pcr_positive_hitids}",
        f"Raw BLAST HSPs: {len(raw_hits)}",
        "",
        "AMPlicon-level probe statistics:",
        f"Retained amplicons analysed: {total_valid_amplicons}",
        (
            "Exact probe sequence (0 mismatch): "
            f"{exact_probe_amplicons} / {total_valid_amplicons} "
            f"= {_pct(exact_probe_amplicons, total_valid_amplicons):.2f} %"
        ),
        (
            "Full-length probe alignments (any mismatch count): "
            f"{full_length_amplicons} / {total_valid_amplicons} "
            f"= {_pct(full_length_amplicons, total_valid_amplicons):.2f} %"
        ),
        f"0 mismatch: {amplicon_counts['0_MISMATCH']}",
        f"1 mismatch: {amplicon_counts['1_MISMATCH']}",
        f"2 mismatches: {amplicon_counts['2_MISMATCHES']}",
        f">=3 mismatches: {amplicon_counts['GE3_MISMATCHES']}",
        f"Partial/gapped hit only: {amplicon_counts['PARTIAL_ONLY']}",
        f"No BLAST hit: {amplicon_counts['NO_HIT']}",
        "",
        "HITID-level probe statistics (unique PCR-positive targets):",
        f"Unique PCR-positive HitIDs analysed: {pcr_positive_hitids}",
        (
            "Exact probe sequence (0 mismatch): "
            f"{exact_probe_hitids} / {pcr_positive_hitids} "
            f"= {_pct(exact_probe_hitids, pcr_positive_hitids):.2f} %"
        ),
        (
            "Full-length probe alignments (any mismatch count): "
            f"{full_length_hitids} / {pcr_positive_hitids} "
            f"= {_pct(full_length_hitids, pcr_positive_hitids):.2f} %"
        ),
        f"0 mismatch: {counts['0_MISMATCH']}",
        f"1 mismatch: {counts['1_MISMATCH']}",
        f"2 mismatches: {counts['2_MISMATCHES']}",
        f">=3 mismatches: {counts['GE3_MISMATCHES']}",
        f"Partial/gapped hit only: {counts['PARTIAL_ONLY']}",
        f"No BLAST hit: {counts['NO_HIT']}",
        "",
        (
            "Full-length ungapped BLAST matches among PCR-positive HitIDs: "
            f"{full_length_hitids} / {pcr_positive_hitids} "
            f"= {_pct(full_length_hitids, pcr_positive_hitids):.2f} %"
        ),
        (
            "Full-length ungapped probe matches relative to the complete "
            f"validation database: {full_length_hitids} / {total_target_sequences} "
            f"= {_pct(full_length_hitids, total_target_sequences):.2f} %"
        ),
        "",
        "Full-length ungapped definition:",
        f"- query starts at 1 and ends at {probe_length};",
        f"- alignment length = {probe_length} nt;",
        "- zero gap openings.",
        "",
        "This version reports BLAST results only.",
        "No probe optimization or IUPAC substitution is proposed.",
        "Subject coordinates refer to extracted PCR amplicons, not full genomes.",
        "BLAST sequence matches do not establish in-vitro probe performance.",
    ]
    if non_target_classes:
        summary_lines.extend([
            "",
            "CAUTION: QPCR probe statistics include PCR products not classified TARGET.",
            "Other retained classes: " + ", ".join(non_target_classes),
            "These selected-product statistics are not strict LEFT+RIGHT coverage.",
        ])
    summary_lines.extend([
        f"Raw BLAST output: {compact_path(raw_file)}",
        f"BLAST query FASTA: {compact_path(query_file)}",
        f"Visual alignments by amplicon: {alignment_amplicon_file}",
        f"Visual alignments by HitID: {alignment_hitid_file}",
        f"Mismatch positions TSV: {mismatch_positions_file}",
        f"Per-variant statistics TSV: {variant_analysis['stats_file']}",
        f"HitID x probe-variant matrix TSV: {variant_analysis['matrix_file']}",
    ])
    # Complementary file from the revised probe_alignment.py; do not assume
    # its presence when using an older version of that module.
    mismatch_amplicon_file = scheme_dir / "probe_blast_mismatch_positions_by_amplicon.tsv"
    if mismatch_amplicon_file.is_file():
        summary_lines.append(f"Mismatch positions by amplicon: {mismatch_amplicon_file}")

    summary_file.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    section(f"Probe results — {scheme}")
    if non_target_classes:
        print(
            "WARNING: probe statistics include non-TARGET PCR products: "
            + ", ".join(non_target_classes)
        )
    print("Biological coverage — unique PCR-positive targets")
    print(f"  PCR-positive HitIDs   {pcr_positive_hitids}")
    for key, label in (
        ("0_MISMATCH", "Exact probe"),
        ("1_MISMATCH", "1 mismatch"),
        ("2_MISMATCHES", "2 mismatches"),
        ("GE3_MISMATCHES", ">=3 mismatches"),
        ("PARTIAL_ONLY", "Partial/gapped"),
        ("NO_HIT", "No hit"),
    ):
        print(f"  {label:<21} {counts[key]:>4}  {_pct(counts[key], pcr_positive_hitids):6.2f} %")
    print(f"  {'Full-length site':<21} {full_length_hitids:>4}  {_pct(full_length_hitids, pcr_positive_hitids):6.2f} %")

    print("\nTechnical amplicon statistics")
    print(f"  Retained amplicons    {total_valid_amplicons}")
    for key, label in (
        ("0_MISMATCH", "Exact probe"),
        ("1_MISMATCH", "1 mismatch"),
        ("2_MISMATCHES", "2 mismatches"),
        ("GE3_MISMATCHES", ">=3 mismatches"),
        ("PARTIAL_ONLY", "Partial/gapped"),
        ("NO_HIT", "No hit"),
    ):
        print(f"  {label:<21} {amplicon_counts[key]}")

    if _run_management.VERBOSE:
        print(f"\nRaw BLAST               {raw_file}")
        print(f"Amplicon summary         {amplicon_file}")
        print(f"HitID summary            {hitid_file}")
        print(f"Alignment by amplicon    {alignment_amplicon_file}")
        print(f"Alignment by HitID       {alignment_hitid_file}")
        print(f"Mismatch positions       {mismatch_positions_file}")
        if mismatch_amplicon_file.is_file():
            print(f"Mismatch positions/amp    {mismatch_amplicon_file}")
        print(f"Variant statistics       {variant_analysis['stats_file']}")
        print(f"HitID x variant matrix   {variant_analysis['matrix_file']}")
        print(f"BLAST summary            {summary_file}")

    return {
        "raw_hsps": len(raw_hits),
        "amplicon_total": total_valid_amplicons,
        "amplicon_exact_0": exact_probe_amplicons,
        "amplicon_full_length": full_length_amplicons,
        "amplicon_1_mismatch": amplicon_counts["1_MISMATCH"],
        "amplicon_2_mismatch": amplicon_counts["2_MISMATCHES"],
        "amplicon_ge3_mismatch": amplicon_counts["GE3_MISMATCHES"],
        "exact_0": counts["0_MISMATCH"],
        "mismatch_1": counts["1_MISMATCH"],
        "mismatch_2": counts["2_MISMATCHES"],
        "mismatch_ge3": counts["GE3_MISMATCHES"],
        "partial_only": counts["PARTIAL_ONLY"],
        "no_hit": counts["NO_HIT"],
        "full_length_hitids": full_length_hitids,
        "pcr_positive_hitids": pcr_positive_hitids,
        "amplicon_summary": amplicon_file,
        "hitid_summary": hitid_file,
        "blast_summary": summary_file,
        "alignment_amplicon_file": alignment_amplicon_file,
        "alignment_hitid_file": alignment_hitid_file,
        "mismatch_positions_file": mismatch_positions_file,
        "variant_statistics_file": variant_analysis["stats_file"],
        "variant_hitid_matrix_file": variant_analysis["matrix_file"],
        # Additive, compatible with older callers that ignore this new key.
        "mismatch_positions_by_amplicon_file": (
            mismatch_amplicon_file if mismatch_amplicon_file.is_file() else None
        ),
    }


def analyse_probe_with_blast(
    scheme: str,
    probe: str,
    valid_amplicons_fasta: Path,
    valid_rows: list[dict[str, object]],
    scheme_dir: Path,
    total_target_sequences: int,
    threads: int,
) -> dict[str, object]:
    """Run BLAST on the original VarVAMP probe, then summarize its results."""
    raw_file, query_file, variant_count = run_probe_blast(
        scheme,
        probe,
        valid_amplicons_fasta,
        valid_rows,
        scheme_dir,
        threads,
    )
    return summarize_probe_blast(
        scheme,
        probe,
        raw_file,
        query_file,
        variant_count,
        valid_rows,
        scheme_dir,
        total_target_sequences,
    )
