
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aymane Faham
"""BLAST probe-hit classification, visual alignments and mismatch locations.

Report coordinates are local to the extracted PCR product. Human-readable
reports distinguish retained products from unique HitIDs; TSV schemas and
the existing classification rules remain unchanged.
"""

from __future__ import annotations

import csv
from pathlib import Path


def classify_full_length_probe_hit(
    hit: dict[str, object],
    probe_length: int,
) -> tuple[bool, str]:
    """
    Define transparent BLAST classes without imposing a biological PASS/FAIL.

    A full-length ungapped hit spans the complete probe query, has an aligned
    length equal to the probe length, and has no gap openings. When aligned
    sequences are supplied, verify their lengths and absence of gap symbols.
    """
    if probe_length <= 0:
        raise ValueError("Probe length must be greater than zero.")

    full_length = (
        int(hit["qstart"]) == 1
        and int(hit["qend"]) == probe_length
        and int(hit["length"]) == probe_length
        and int(hit["gapopen"]) == 0
    )

    # The current BLAST outfmt includes qseq/sseq. Check them when present
    # instead of blindly trusting only the numerical HSP fields.
    if full_length and "qseq" in hit and "sseq" in hit:
        query = str(hit["qseq"]).upper()
        subject = str(hit["sseq"]).upper()
        full_length = (
            len(query) == len(subject) == probe_length
            and "-" not in query
            and "-" not in subject
        )

    if not full_length:
        return False, "PARTIAL_OR_GAPPED"

    mismatches = int(hit["mismatch"])
    if mismatches < 0 or mismatches > probe_length:
        raise ValueError("BLAST mismatch count is outside the probe length.")
    if mismatches == 0:
        return True, "0_MISMATCH"
    if mismatches == 1:
        return True, "1_MISMATCH"
    if mismatches == 2:
        return True, "2_MISMATCHES"
    return True, "GE3_MISMATCHES"


def build_blast_match_line(
    query_aligned: str,
    subject_aligned: str,
) -> str:
    """
    Create a BLAST-like visual match line.

    | exact character identity, . non-identical bases, blank alignment gap.
    An IUPAC ambiguity match is not treated as exact identity.
    """
    if len(query_aligned) != len(subject_aligned):
        raise ValueError(
            "BLAST qseq/sseq lengths differ; cannot create a reliable match line."
        )

    symbols: list[str] = []
    for query_base, subject_base in zip(
        query_aligned.upper(),
        subject_aligned.upper(),
    ):
        if query_base == "-" or subject_base == "-":
            symbols.append(" ")
        elif query_base == subject_base:
            symbols.append("|")
        else:
            symbols.append(".")

    return "".join(symbols)


def extract_full_length_mismatches(
    row: dict[str, object],
) -> list[dict[str, object]]:
    """
    Extract mismatch positions from a full-length ungapped BLAST alignment.

    ProbePosition is 1-based in the concrete BLAST query variant.
    SubjectCoordinate is 1-based in the EXTRACTED PCR AMPLICON supplied to
    BLAST, not directly in the source validation genome.
    On the reverse strand, sseq bases are reported in BLAST's aligned
    orientation and SubjectCoordinate decreases from SubjectStart.
    """
    if str(row["FullLengthUngapped"]) != "YES":
        return []

    query = str(row["QueryAligned"]).upper()
    subject = str(row["SubjectAligned"]).upper()

    if len(query) != len(subject) or "-" in query or "-" in subject:
        raise ValueError(
            f"Inconsistent full-length ungapped BLAST alignment for "
            f"AmpID={row['AmpID']}: unequal lengths or gap characters."
        )
    if not query:
        raise ValueError(f"Empty full-length BLAST alignment for AmpID={row['AmpID']}.")

    subject_start = int(row["SubjectStart"])
    subject_end = int(row["SubjectEnd"])
    if abs(subject_end - subject_start) + 1 != len(subject):
        raise ValueError(
            f"Inconsistent BLAST subject coordinates for AmpID={row['AmpID']}: "
            f"{subject_start}..{subject_end} does not span {len(subject)} bases."
        )

    subject_step = 1 if subject_end >= subject_start else -1
    mismatch_rows: list[dict[str, object]] = []

    for probe_position, (query_base, subject_base) in enumerate(
        zip(query, subject), start=1,
    ):
        if query_base != subject_base:
            mismatch_rows.append(
                {
                    "AmpID": int(row["AmpID"]),
                    "HitID": str(row["HitID"]),
                    "BlastCategory": str(row["BlastCategory"]),
                    "QueryVariant": str(row["QueryVariant"]),
                    "ProbePosition": probe_position,
                    "ProbeBase": query_base,
                    "TargetBase": subject_base,
                    "SubjectCoordinate": subject_start + (probe_position - 1) * subject_step,
                    "SubjectStrand": "+" if subject_step == 1 else "-",
                }
            )

    return mismatch_rows


def format_probe_blast_alignment_block(
    row: dict[str, object],
) -> str:
    """Create one human-readable BLAST alignment block."""
    category = str(row["BlastCategory"])
    hit_id = str(row["HitID"])
    amp_id = int(row["AmpID"])
    amp_size = int(row["AmpliconSize"])

    lines = [
        "=" * 78,
        f"HitID: {hit_id} | AmpID: {amp_id} | Amplicon size: {amp_size} bp",
        f"Category: {category}",
        f"Full-length ungapped: {row['FullLengthUngapped']}",
    ]

    if category == "NO_HIT":
        lines.extend(
            [
                "No BLAST HSP was reported under the selected search parameters.",
                "The PCR product was retained; NO_HIT describes only the probe search.",
                "",
            ]
        )
        return "\n".join(lines)

    qseq = str(row["QueryAligned"])
    sseq = str(row["SubjectAligned"])
    match_line = build_blast_match_line(qseq, sseq)

    sstart = int(row["SubjectStart"])
    send = int(row["SubjectEnd"])
    strand = "+" if send >= sstart else "-"

    lines.extend(
        [
            (
                f"Identity: {row['PercentIdentity']}% | "
                f"Alignment: {row['AlignmentLength']} nt | "
                f"Mismatches: {row['Mismatches']} | "
                f"Gap openings: {row['GapOpenings']}"
            ),
            (
                f"Query variant: {row['QueryVariant']} | "
                f"Query coordinates: {row['QueryStart']}..{row['QueryEnd']}"
            ),
            (
                f"Amplicon coordinates (1-based): {sstart}..{send} | "
                f"Strand on amplicon: {strand}"
            ),
            f"E-value: {row['Evalue']} | Bit score: {row['BitScore']}",
            "",
            f"Probe  {str(row['QueryStart']).rjust(4)}  {qseq}  {row['QueryEnd']}",
            f"             {match_line}",
            f"Target {str(sstart).rjust(4)}  {sseq}  {send}",
        ]
    )

    mismatch_rows = extract_full_length_mismatches(row)

    if str(row["FullLengthUngapped"]) == "YES":
        if mismatch_rows:
            mismatch_text = ", ".join(
                (
                    f"pos{item['ProbePosition']} "
                    f"{item['ProbeBase']}>{item['TargetBase']} "
                    f"(amplicon:{item['SubjectCoordinate']})"
                )
                for item in mismatch_rows
            )
            lines.extend(["", f"Mismatch positions: {mismatch_text}"])
        else:
            lines.extend(["", "Mismatch positions: none in this selected full-length alignment"])
    else:
        lines.extend(
            [
                "",
                (
                    "Note: this is not a full-length ungapped alignment; "
                    "mismatch-position interpretation is not used."
                ),
            ]
        )

    lines.append("")
    return "\n".join(lines)


def write_probe_blast_alignment_reports(
    amplicon_summary: list[dict[str, object]],
    hitid_summary: list[dict[str, object]],
    scheme_dir: Path,
) -> tuple[Path, Path, Path]:
    """Write BLAST visual alignments and machine-readable mismatch positions.

    Preserve the existing three returned paths. The original mismatch TSV is
    based on the best amplicon for each HitID; an additional TSV records one
    selected BLAST HSP per retained amplicon for scientific traceability.
    """
    category_order = {
        "0_MISMATCH": 0,
        "1_MISMATCH": 1,
        "2_MISMATCHES": 2,
        "GE3_MISMATCHES": 3,
        "PARTIAL_ONLY": 4,
        "NO_HIT": 5,
    }

    def sort_rows(rows: list[dict[str, object]]) -> list[dict[str, object]]:
        return sorted(
            rows,
            key=lambda row: (
                category_order.get(str(row["BlastCategory"]), 99),
                str(row["HitID"]),
                int(row["AmpID"]),
            ),
        )

    scheme_dir.mkdir(parents=True, exist_ok=True)

    amplicon_report = scheme_dir / "probe_blast_alignments_by_amplicon.txt"
    hitid_report = scheme_dir / "probe_blast_alignments_by_hitid.txt"
    mismatch_file = scheme_dir / "probe_blast_mismatch_positions.tsv"
    mismatch_amplicon_file = scheme_dir / "probe_blast_mismatch_positions_by_amplicon.tsv"

    coordinate_note = (
        "Coordinates are 1-based: ProbePosition refers to the concrete query; "
        "SubjectCoordinate refers to the extracted MFEprimer amplicon, not the validation genome.\n"
        "On the reverse strand, TargetBase is in BLAST's aligned orientation.\n"
    )
    symbol_note = (
        "Symbols: | exact character identity, . mismatch, blank = gap\n"
        + coordinate_note
        + "Mismatch TSVs contain only selected full-length ungapped alignments; "
        "absence of a mismatch row is not proof of an exact match.\n"
        + "Results describe predicted sequence matches, not experimental qPCR performance.\n\n"
    )

    def write_report_header(handle, title: str, rows: list[dict[str, object]], mismatch_path: Path) -> None:
        handle.write(title + "\n")
        handle.write(f"Alignment blocks: {len(rows)} | Unique HitIDs: {len({str(row['HitID']) for row in rows})}\n")
        handle.write(f"Associated mismatch table: {mismatch_path.name}\n")
        handle.write(symbol_note)
        if not rows:
            handle.write("No retained PCR products to display.\n")

    with amplicon_report.open("w", encoding="utf-8") as handle:
        write_report_header(handle, "BLAST probe alignments — one block per retained MFEprimer amplicon",
                            amplicon_summary, mismatch_amplicon_file)
        for row in sort_rows(amplicon_summary):
            handle.write(format_probe_blast_alignment_block(row))

    with hitid_report.open("w", encoding="utf-8") as handle:
        write_report_header(handle, "BLAST probe alignments — best amplicon per unique HitID",
                            hitid_summary, mismatch_file)
        for row in sort_rows(hitid_summary):
            handle.write(format_probe_blast_alignment_block(row))

    mismatch_columns = [
        "AmpID",
        "HitID",
        "BlastCategory",
        "QueryVariant",
        "ProbePosition",
        "ProbeBase",
        "TargetBase",
        "SubjectCoordinate",
        "SubjectStrand",
    ]

    def write_mismatch_table(path: Path, rows: list[dict[str, object]]) -> None:
        mismatch_rows: list[dict[str, object]] = []
        for row in rows:
            mismatch_rows.extend(extract_full_length_mismatches(row))
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=mismatch_columns, delimiter="\t")
            writer.writeheader()
            writer.writerows(mismatch_rows)

    # Historical output remains the best probe match per unique HitID.
    write_mismatch_table(mismatch_file, hitid_summary)
    # Additive output retains differences in each selected PCR amplicon.
    write_mismatch_table(mismatch_amplicon_file, amplicon_summary)

    return amplicon_report, hitid_report, mismatch_file
