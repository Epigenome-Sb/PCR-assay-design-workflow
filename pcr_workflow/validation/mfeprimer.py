# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aymane Faham
"""MFEprimer 3.x report parsing, PCR product classification and target coverage.

Individual assays are classified by primer identities. Genomic coordinates in
MFEprimer's ``Binding sites`` are *template-binding* intervals, not necessarily
the entire synthesized product when a primer contains unpaired 5' bases.

The module deliberately does not infer experimentally validated PCR success,
correct genomic locus, or multiplex compatibility from role classification.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

from . import run_management as _run_management
from .run_management import compact_path, section


# Keep this input format strict: several other modules depend on the legacy
# MFEprimer 3.x full text report, not on CSV or later report layouts.
_PRODUCT_COUNT_RE = re.compile(
    r"Descriptions\s+of\s+\[\s*(\d+)\s*\]\s+potential\s+amplicons",
    re.IGNORECASE,
)
_SUMMARY_HEADER_RE = re.compile(r"^AmpID\s+HitID\s+Size\b", re.IGNORECASE)
_SUMMARY_ROW_RE = re.compile(r"^\s*(\d+)\s+(\S+)\s+(\d+)\s+")
_SEQUENCE_HEADER_RE = re.compile(
    r"^>Amp_(\d+)\s+(\S+)\s+\+\s+(\S+)\s+==>\s+(\S+)"
)
_SEQUENCE_RE = re.compile(r"^[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+$")
_DETAIL_HEADER_RE = re.compile(
    r"^\s*Amp\s+(\d+):\s+(\S+)\s+\+\s+(\S+)\s+==>\s+(\S+)",
    re.IGNORECASE,
)
_BINDING_SITES_RE = re.compile(
    r"^\s*Binding\s+sites\s*:\s*"
    r"(\d+)\s*\(\s*(\d+)\s*/\s*(\d+)\s*\)\s*"
    r"\.\.\.\s*"
    r"(\d+)\s*\(\s*(\d+)\s*/\s*(\d+)\s*\)",
    re.IGNORECASE,
)


def normalize_primer_identifier(value: str) -> str:
    """Compare primer/scheme names without separators or case differences.

    Examples::

        varVAMP_0       -> varvamp0
        VARVAMP-0       -> varvamp0
        varVAMP_0_LEFT  -> varvamp0left
    """
    return re.sub(r"[^A-Za-z0-9]+", "", value).lower()


def parse_primer_identity(primer_name: str) -> tuple[str | None, str | None]:
    """Extract the scheme and LEFT/RIGHT role from a MFEprimer primer ID.

    Real roles must be separate tokens. Concrete degeneracy variants such as
    ``varVAMP_0_LEFT.1`` and decorations ``varVAMP_0_LEFT(+)`` are accepted.
    """
    raw = primer_name.strip().lstrip(">")
    role_match = re.search(
        r"(^|[^A-Za-z0-9])(LEFT|RIGHT)(?=$|[^A-Za-z0-9])",
        raw,
        flags=re.IGNORECASE,
    )
    if not role_match:
        return None, None

    role = role_match.group(2).upper()
    scheme = re.sub(r"[^A-Za-z0-9]+$", "", raw[:role_match.start(2)]).strip()
    if not scheme:
        return None, role
    return scheme, role


def same_scheme(observed: str | None, expected: str) -> bool:
    """Compare schemes while ignoring their punctuation and case."""
    return (
        observed is not None
        and normalize_primer_identifier(observed)
        == normalize_primer_identifier(expected)
    )


def classify_mfeprimer_product(
    primer_1: str,
    primer_2: str,
    expected_scheme: str,
) -> tuple[str, str, str]:
    """Classify roles and scheme membership; this is *not* locus validation.

    TARGET: one LEFT and one RIGHT from the expected scheme.
    SELF_PRIMING: LEFT+LEFT or RIGHT+RIGHT from that scheme.
    CROSS_SCHEME: recognizable primers from two different schemes.
    OTHER: unknown identities or a same-scheme pair outside the expected scheme.

    With a single pair per report, CROSS_SCHEME=0 is not a multiplex result.
    """
    scheme_1, role_1 = parse_primer_identity(primer_1)
    scheme_2, role_2 = parse_primer_identity(primer_2)
    if role_1 is None or role_2 is None:
        return "OTHER", role_1 or "UNKNOWN", role_2 or "UNKNOWN"
    if scheme_1 is None or scheme_2 is None:
        return "OTHER", role_1, role_2
    if normalize_primer_identifier(scheme_1) != normalize_primer_identifier(scheme_2):
        return "CROSS_SCHEME", role_1, role_2
    if not same_scheme(scheme_1, expected_scheme):
        return "OTHER", role_1, role_2
    if {role_1, role_2} == {"LEFT", "RIGHT"}:
        return "TARGET", role_1, role_2
    if role_1 == role_2 and role_1 in {"LEFT", "RIGHT"}:
        return "SELF_PRIMING", role_1, role_2
    return "OTHER", role_1, role_2


def _read_mfeprimer_summary(lines: list[str]) -> dict[int, dict[str, object]]:
    """Parse the AmpID/HitID/Size table without fixed-width assumptions."""
    summary_by_ampid: dict[int, dict[str, object]] = {}
    in_table = False
    for line in lines:
        stripped = line.strip()
        if _SUMMARY_HEADER_RE.match(stripped):
            in_table = True
            continue
        if in_table and re.match(r"^Amplicon\s+details\b", stripped, re.IGNORECASE):
            break
        if not in_table:
            continue
        match = _SUMMARY_ROW_RE.match(line)
        if not match:
            continue
        amp_id = int(match.group(1))
        if amp_id in summary_by_ampid:
            raise RuntimeError(f"Duplicate AmpID {amp_id} in MFEprimer summary table.")
        summary_by_ampid[amp_id] = {
            "hit_id": match.group(2),
            "size": int(match.group(3)),
        }
    return summary_by_ampid


def _read_binding_details(lines: list[str]) -> dict[int, dict[str, object]]:
    """Extract 1-based template-binding positions and primer-match lengths.

    A binding interval may be shorter than PCR product size because unmatched
    5' terminal primer bases can be incorporated into the synthesized product.
    The returned positions describe the observed template interval only.
    """
    result: dict[int, dict[str, object]] = {}
    current_id: int | None = None
    for line in lines:
        header = _DETAIL_HEADER_RE.match(line)
        if header:
            current_id = int(header.group(1))
            if current_id in result:
                raise RuntimeError(f"Duplicate 'Amp {current_id}' detail block.")
            result[current_id] = {
                "primer_1": header.group(2),
                "primer_2": header.group(3),
                "hit_id": header.group(4),
            }
            continue

        if current_id is None:
            continue
        sites = _BINDING_SITES_RE.match(line)
        if not sites:
            continue
        item = result[current_id]
        if "binding_start_1based" in item:
            raise RuntimeError(f"Repeated binding-site line for Amp_{current_id}.")

        site_1, matched_1, primer_len_1, site_2, matched_2, primer_len_2 = (
            int(value) for value in sites.groups()
        )
        if (
            min(site_1, site_2) < 1
            or min(primer_len_1, primer_len_2) < 1
            or not (0 <= matched_1 <= primer_len_1)
            or not (0 <= matched_2 <= primer_len_2)
        ):
            raise RuntimeError(f"Invalid binding-site or primer-match values for Amp_{current_id}.")

        start, end = sorted((site_1, site_2))
        item.update({
            "binding_site_1": site_1,
            "binding_site_2": site_2,
            "binding_start_1based": start,
            "binding_end_1based": end,
            "binding_span_nt": end - start + 1,
            "primer_1_matched": matched_1,
            "primer_1_length": primer_len_1,
            "primer_2_matched": matched_2,
            "primer_2_length": primer_len_2,
            "primer_1_unpaired_5prime": primer_len_1 - matched_1,
            "primer_2_unpaired_5prime": primer_len_2 - matched_2,
        })
    return result


def _read_amplicon_sequences(lines: list[str]) -> list[dict[str, object]]:
    """Recover exact PCR products from FASTA-like blocks in a text report."""
    parsed_blocks: list[dict[str, object]] = []
    current: dict[str, object] | None = None
    sequence_parts: list[str] = []

    def flush_current() -> None:
        nonlocal current, sequence_parts
        if current is None:
            return
        sequence = "".join(sequence_parts).upper()
        if not sequence:
            raise RuntimeError(f"No amplicon sequence found for Amp_{current['amp_id']}.")
        current["sequence"] = sequence
        current["sequence_length"] = len(sequence)
        parsed_blocks.append(current)
        current = None
        sequence_parts = []

    for raw_line in lines:
        stripped = raw_line.strip()
        match = _SEQUENCE_HEADER_RE.match(stripped)
        if match:
            flush_current()
            current = {
                "amp_id": int(match.group(1)),
                "primer_1": match.group(2),
                "primer_2": match.group(3),
                "hit_id": match.group(4),
            }
            sequence_parts = []
            continue
        if current is None:
            continue
        if stripped and _SEQUENCE_RE.fullmatch(stripped):
            sequence_parts.append(stripped)
            continue
        if sequence_parts:
            flush_current()
    flush_current()
    return parsed_blocks


def parse_mfeprimer3_report(report_file: Path) -> dict[str, object]:
    """Parse and cross-check a legacy MFEprimer 3.x specificity text report.

    Keeps the original ``expected_count``, ``summary_by_ampid`` and
    ``amplicons`` fields; adds optional validated template-binding coordinates.

    Missing binding sites remain explicitly missing (not fabricated).
    """
    if not report_file.is_file():
        raise FileNotFoundError(f"MFEprimer report not found: {report_file}")

    lines = report_file.read_text(encoding="utf-8", errors="replace").splitlines()
    expected_count: int | None = None
    for line in lines:
        count_match = _PRODUCT_COUNT_RE.search(line)
        if count_match:
            expected_count = int(count_match.group(1))
            break

    summary_by_ampid = _read_mfeprimer_summary(lines)
    binding_by_ampid = _read_binding_details(lines)
    parsed_blocks = _read_amplicon_sequences(lines)

    if expected_count == 0 and not parsed_blocks:
        if summary_by_ampid or binding_by_ampid:
            raise RuntimeError("MFEprimer reports zero products but contains product details.")
        return {
            "expected_count": 0,
            "summary_by_ampid": summary_by_ampid,
            "amplicons": [],
            "binding_by_ampid": {},
        }

    if not parsed_blocks:
        raise RuntimeError(
            "No '>Amp_N ... ==> HitID' amplicon sequence blocks were found "
            "in the MFEprimer report. This parser expects the legacy "
            "MFEprimer 3.x text report."
        )

    amp_ids = [int(item["amp_id"]) for item in parsed_blocks]
    if len(amp_ids) != len(set(amp_ids)):
        raise RuntimeError("Duplicate AmpID values were found in the MFEprimer sequence blocks.")
    if expected_count is not None and len(parsed_blocks) != expected_count:
        raise RuntimeError(
            "MFEprimer report consistency check failed: "
            f"report announces {expected_count} potential amplicons, "
            f"but {len(parsed_blocks)} sequence blocks were parsed."
        )
    if set(summary_by_ampid) != set(amp_ids):
        raise RuntimeError(
            "AmpID mismatch between MFEprimer summary table and sequence blocks."
        )
    if not set(binding_by_ampid).issubset(set(amp_ids)):
        raise RuntimeError("Binding-site details refer to an unknown AmpID.")

    for item in parsed_blocks:
        amp_id = int(item["amp_id"])
        table = summary_by_ampid[amp_id]
        if str(table["hit_id"]) != str(item["hit_id"]):
            raise RuntimeError(
                f"HitID mismatch for Amp_{amp_id}: "
                f"table={table['hit_id']} vs details={item['hit_id']}."
            )
        size = int(table["size"])
        if size != int(item["sequence_length"]):
            raise RuntimeError(
                f"Size mismatch for Amp_{amp_id}: table reports {size} bp "
                f"but extracted sequence contains {item['sequence_length']} nt."
            )
        item["size"] = size

        binding = binding_by_ampid.get(amp_id)
        if not binding:
            item["binding_status"] = "NOT_REPORTED"
            continue
        for key in ("primer_1", "primer_2", "hit_id"):
            if str(item[key]) != str(binding[key]):
                raise RuntimeError(
                    f"{key} mismatch for Amp_{amp_id}: "
                    f"FASTA={item[key]} vs detail={binding[key]}"
                )
        # The full primer sequence includes 5' overhangs which are absent from
        # the template binding span. Confirm this before using the interval.
        span = int(binding["binding_span_nt"])
        unpaired = (
            int(binding["primer_1_unpaired_5prime"])
            + int(binding["primer_2_unpaired_5prime"])
        )
        item.update(binding)
        item["product_minus_binding_span_nt"] = size - span
        item["binding_status"] = (
            "VALIDATED" if size - span == unpaired else "SIZE_SPAN_MISMATCH"
        )
        # Do not abort all sequence extraction because a report's geometric
        # annotations cannot be reconciled. Such intervals will not enter BED.

    return {
        "expected_count": expected_count,
        "summary_by_ampid": summary_by_ampid,
        "amplicons": parsed_blocks,
        "binding_by_ampid": binding_by_ampid,
    }


def _write_amplicon_fasta(
    output_file: Path,
    rows: list[dict[str, object]],
    scheme: str,
) -> None:
    """Write the exact MFEprimer predicted PCR sequences in a stable layout."""
    with output_file.open("w", encoding="utf-8") as handle:
        for row in rows:
            pair = f"{row['Role1']}+{row['Role2']}"
            handle.write(
                f">Amp_{row['AmpID']}|HitID={row['HitID']}|"
                f"Scheme={scheme}|Pair={pair}|Size={row['Size']}\n"
            )
            sequence = str(row["Sequence"])
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start:start + 80] + "\n")


def _write_binding_bed(
    output_file: Path,
    rows: list[dict[str, object]],
    scheme: str,
) -> int:
    """Write 0-based half-open BED intervals for validated template bindings.

    Coordinates are taken directly from MFEprimer binding sites (1-based,
    inclusive). They are NOT extended for PCR-added 5' overhang bases and do
    not imply a genomic breadth percentage for incomplete validation FASTAs.
    """
    written = 0
    with output_file.open("w", encoding="utf-8") as handle:
        for row in rows:
            if row.get("BindingStatus") != "VALIDATED":
                continue
            start = row.get("BindingStart1")
            end = row.get("BindingEnd1")
            if start is None or end is None:
                continue
            name = f"{scheme}|Amp_{row['AmpID']}|{row['ProductClass']}"
            handle.write(
                f"{row['HitID']}\t{int(start) - 1}\t{int(end)}\t"
                f"{name}\t0\t.\n"
            )
            written += 1
    return written


def analyse_and_extract_mfeprimer_amplicons(
    report_file: Path,
    scheme: str,
    scheme_dir: Path,
    total_target_sequences: int,
    min_target_size: int | None,
    max_target_size: int | None,
    exclude_self_priming: bool = True,
) -> dict[str, object]:
    """Classify, retain and export predicted MFEprimer products.

    ``coverage_pct`` keeps the historical *selected product classes* metric so
    existing reporting code remains compatible. ``target_coverage_pct`` is the
    stricter role-based LEFT+RIGHT metric. Neither proves the genomic locus is
    correct. A TILED breadth metric requires subsequent coordinate validation
    against *all* validation genomes, including those with zero products.

    The historical ``valid_target_amplicons`` key counts all selected-class
    products (including SELF_PRIMING when requested). The explicit
    ``retained_target_products`` and ``unique_target_hitids`` keys distinguish
    TARGET-only counts without changing the existing export schemas.
    """
    if total_target_sequences <= 0:
        raise ValueError("Total target sequence count must be greater than zero.")
    if (min_target_size is None) != (max_target_size is None):
        raise ValueError("Specify both minimum and maximum target sizes, or neither.")
    if min_target_size is not None and min_target_size > max_target_size:
        raise ValueError("Minimum target size cannot exceed maximum target size.")

    parsed = parse_mfeprimer3_report(report_file)
    amplicons = list(parsed["amplicons"])
    allowed_classes = (
        {"TARGET"} if exclude_self_priming else {"TARGET", "SELF_PRIMING"}
    )

    all_rows: list[dict[str, object]] = []
    valid_rows: list[dict[str, object]] = []
    non_target_rows: list[dict[str, object]] = []
    target_only_rows: list[dict[str, object]] = []

    for item in amplicons:
        classification, role_1, role_2 = classify_mfeprimer_product(
            str(item["primer_1"]),
            str(item["primer_2"]),
            scheme,
        )
        size = int(item["size"])
        size_pass = (
            True if min_target_size is None
            else min_target_size <= size <= max_target_size
        )
        coverage_eligible = classification in allowed_classes and size_pass
        target_only = classification == "TARGET" and size_pass
        row = {
            "AmpID": int(item["amp_id"]),
            "HitID": str(item["hit_id"]),
            "Primer1": str(item["primer_1"]),
            "Primer2": str(item["primer_2"]),
            "Role1": role_1,
            "Role2": role_2,
            "ProductClass": classification,
            "Size": size,
            "SizePass": "YES" if size_pass else "NO",
            "CoverageEligible": "YES" if coverage_eligible else "NO",
            "Sequence": str(item["sequence"]).upper(),
            "BindingStart1": item.get("binding_start_1based"),
            "BindingEnd1": item.get("binding_end_1based"),
            "BindingSpanNt": item.get("binding_span_nt"),
            "BindingStatus": item.get("binding_status", "NOT_REPORTED"),
            "ProductMinusBindingSpanNt": item.get("product_minus_binding_span_nt"),
            "Primer1Matched": item.get("primer_1_matched"),
            "Primer1Length": item.get("primer_1_length"),
            "Primer2Matched": item.get("primer_2_matched"),
            "Primer2Length": item.get("primer_2_length"),
            "Primer1Unpaired5Prime": item.get("primer_1_unpaired_5prime"),
            "Primer2Unpaired5Prime": item.get("primer_2_unpaired_5prime"),
        }
        all_rows.append(row)
        if coverage_eligible:
            valid_rows.append(row)
        if target_only:
            target_only_rows.append(row)
        if classification != "TARGET":
            non_target_rows.append(row)

    # Preserve first-occurrence order and avoid double-counting genomes.
    if len({str(row["HitID"]) for row in all_rows}) > total_target_sequences:
        raise ValueError("Reported distinct HitIDs exceed the validation sequence count.")
    unique_positive_hitids = list(dict.fromkeys(str(row["HitID"]) for row in valid_rows))
    target_positive_hitids = list(dict.fromkeys(str(row["HitID"]) for row in target_only_rows))
    selected_positive_count = len(unique_positive_hitids)
    coverage_pct = 100.0 * selected_positive_count / total_target_sequences
    target_coverage_pct = 100.0 * len(target_positive_hitids) / total_target_sequences
    additional_selected_products = len(valid_rows) - selected_positive_count

    scheme_dir.mkdir(parents=True, exist_ok=True)
    all_tsv = scheme_dir / "amplicons_all.tsv"
    valid_tsv = scheme_dir / "amplicons_valid.tsv"
    valid_fasta = scheme_dir / "amplicons_valid.fasta"
    hitids_file = scheme_dir / "positive_hitids.txt"
    non_target_tsv = scheme_dir / "non_target_products.tsv"
    summary_file = scheme_dir / "coverage_summary.txt"

    # New, additive files: do not remove or rename existing downstream files.
    all_fasta = scheme_dir / "amplicons_all.fasta"
    target_only_tsv = scheme_dir / "amplicons_target_only.tsv"
    binding_all_bed = scheme_dir / "binding_sites_all.bed"
    binding_valid_bed = scheme_dir / "binding_sites_valid.bed"

    old_columns = [
        "AmpID", "HitID", "Primer1", "Primer2", "Role1", "Role2",
        "ProductClass", "Size", "SizePass", "CoverageEligible",
    ]
    coordinate_columns = [
        "BindingStart1", "BindingEnd1", "BindingSpanNt", "BindingStatus",
        "ProductMinusBindingSpanNt", "Primer1Matched", "Primer1Length",
        "Primer2Matched", "Primer2Length",
        "Primer1Unpaired5Prime", "Primer2Unpaired5Prime",
    ]
    tsv_columns = old_columns + coordinate_columns

    def write_rows(path: Path, rows: list[dict[str, object]]) -> None:
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle, fieldnames=tsv_columns, delimiter="\t", extrasaction="ignore",
            )
            writer.writeheader()
            writer.writerows(rows)

    write_rows(all_tsv, all_rows)
    write_rows(valid_tsv, valid_rows)
    write_rows(non_target_tsv, non_target_rows)
    write_rows(target_only_tsv, target_only_rows)
    _write_amplicon_fasta(all_fasta, all_rows, scheme)
    _write_amplicon_fasta(valid_fasta, valid_rows, scheme)
    binding_all_count = _write_binding_bed(binding_all_bed, all_rows, scheme)
    binding_valid_count = _write_binding_bed(binding_valid_bed, valid_rows, scheme)

    hitids_file.write_text(
        "".join(f"{hit_id}\n" for hit_id in unique_positive_hitids),
        encoding="utf-8",
    )

    class_counts: dict[str, int] = {}
    for row in all_rows:
        key = str(row["ProductClass"])
        class_counts[key] = class_counts.get(key, 0) + 1

    unrecognized_examples: list[str] = []
    seen_unrecognized: set[tuple[str, str, str]] = set()
    for row in all_rows:
        product_class = str(row["ProductClass"])
        if product_class not in {"OTHER", "CROSS_SCHEME"}:
            continue
        key = (str(row["Primer1"]), str(row["Primer2"]), product_class)
        if key in seen_unrecognized:
            continue
        seen_unrecognized.add(key)
        unrecognized_examples.append(
            f"{product_class}: {row['Primer1']} + {row['Primer2']}"
        )
        if len(unrecognized_examples) >= 10:
            break

    if min_target_size is None:
        size_filter_text = "none"
    else:
        size_filter_text = f"{min_target_size}-{max_target_size} bp"

    invalid_binding_count = sum(
        row["BindingStatus"] == "SIZE_SPAN_MISMATCH" for row in all_rows
    )
    missing_binding_count = sum(
        row["BindingStatus"] == "NOT_REPORTED" for row in all_rows
    )
    summary_lines = [
        f"MFEprimer PCR-coverage summary — {scheme}",
        "=" * (38 + len(scheme)),
        "",
        f"MFEprimer report: {compact_path(report_file)}",
        f"Total validation sequences: {total_target_sequences}",
        f"Potential amplicons parsed: {len(all_rows)}",
        f"TARGET products (LEFT+RIGHT or RIGHT+LEFT): {class_counts.get('TARGET', 0)}",
        f"SELF_PRIMING products (LEFT+LEFT or RIGHT+RIGHT): {class_counts.get('SELF_PRIMING', 0)}",
        f"CROSS_SCHEME products: {class_counts.get('CROSS_SCHEME', 0)}",
        f"OTHER products: {class_counts.get('OTHER', 0)}",
        f"Amplicon size filter: {size_filter_text}",
        f"Retained amplicons after filtering (selected classes): {len(valid_rows)}",
        f"Unique positive HitIDs (selected classes): {selected_positive_count}",
        "Additional retained products on already-positive HitIDs: "
        f"{additional_selected_products}",
        (
            "Coverage for selected PCR product classes: "
            f"{selected_positive_count} / {total_target_sequences} = {coverage_pct:.2f} %"
        ),
        f"Retained TARGET products: {len(target_only_rows)}",
        f"Unique retained TARGET HitIDs: {len(target_positive_hitids)}",
        (
            "LEFT+RIGHT-only HitID recovery: "
            f"{len(target_positive_hitids)} / {total_target_sequences} "
            f"= {target_coverage_pct:.2f} %"
        ),
        "",
        "Coverage-set definition:",
        (
            "- TARGET only (LEFT+RIGHT / RIGHT+LEFT);"
            if exclude_self_priming
            else "- TARGET plus SELF_PRIMING products;"
        ),
        "- optional amplicon size filter passed.",
        "- TARGET denotes primer roles, not verification of the intended locus.",
        "- This coverage is per-HitID assay recovery, not genomic breadth.",
        "",
        "Binding sites (1-based inclusive positions in validation templates):",
        f"- Validated BED intervals for all products: {binding_all_count}",
        f"- Validated BED intervals for retained products: {binding_valid_count}",
        f"- Unavailable binding intervals: {missing_binding_count}",
        f"- Unreconciled binding intervals: {invalid_binding_count}",
        "- BED coordinates describe the template, not unmatched primer 5' tails.",
        "- No multi-pair or multiplex interaction has been assessed here.",
    ]
    if not exclude_self_priming:
        summary_lines.extend([
            "",
            "CAUTION: Selected-class coverage includes SELF_PRIMING products.",
            "Use LEFT+RIGHT-only values for expected assay recovery assessment.",
        ])
    if unrecognized_examples:
        summary_lines.extend([
            "",
            "Examples of products not recognized as TARGET/SELF_PRIMING:",
            *(f"- {example}" for example in unrecognized_examples),
        ])

    summary_file.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    section(f"MFEprimer results — {scheme}")
    print(f"Validation sequences       {total_target_sequences}")
    print(f"Potential products         {len(all_rows)}")
    print(f"Retained selected-class products {len(valid_rows)}")
    print(f"Reported SELF_PRIMING products   {class_counts.get('SELF_PRIMING', 0)}")
    print(f"Unique selected-class HitIDs     {selected_positive_count}")
    print(f"Selected-class PCR recovery      {coverage_pct:.2f} %")
    if not exclude_self_priming:
        print(f"Retained TARGET products         {len(target_only_rows)}")
        print(f"Unique retained TARGET HitIDs    {len(target_positive_hitids)}")
        print(f"TARGET-only PCR recovery         {target_coverage_pct:.2f} %")
    if class_counts.get("CROSS_SCHEME", 0):
        print(f"Cross-scheme products      {class_counts['CROSS_SCHEME']}")
    if class_counts.get("OTHER", 0):
        print(f"Unclassified products      {class_counts['OTHER']}")
    if invalid_binding_count:
        print(f"Unresolved binding intervals {invalid_binding_count}")

    if unrecognized_examples and _run_management.VERBOSE:
        print("\nUnrecognized primer-name examples:")
        for example in unrecognized_examples[:5]:
            print(f"- {example}")
    if _run_management.VERBOSE:
        print(f"Retained amplicons TSV     {valid_tsv}")
        print(f"Valid amplicons FASTA      {valid_fasta}")
        print(f"Positive HitIDs            {hitids_file}")
        print(f"Non-target products        {non_target_tsv}")
        print(f"Coverage summary           {summary_file}")
        print(f"Binding sites BED          {binding_valid_bed}")

    # Keep the existing return contract; additional keys are additive.
    return {
        "scheme": scheme,
        "potential_amplicons": len(all_rows),
        "target_products": class_counts.get("TARGET", 0),
        "self_priming_products": class_counts.get("SELF_PRIMING", 0),
        "valid_target_amplicons": len(valid_rows),
        "unique_positive_hitids": selected_positive_count,
        "coverage_pct": coverage_pct,
        "valid_tsv": valid_tsv,
        "valid_fasta": valid_fasta,
        "positive_hitids": hitids_file,
        "summary": summary_file,
        "valid_rows": valid_rows,
        "self_priming_excluded": exclude_self_priming,
        "all_rows": all_rows,
        "all_fasta": all_fasta,
        "all_tsv": all_tsv,
        "target_only_rows": target_only_rows,
        "target_only_tsv": target_only_tsv,
        "target_positive_hitids": target_positive_hitids,
        "retained_target_products": len(target_only_rows),
        "unique_target_hitids": len(target_positive_hitids),
        "target_coverage_pct": target_coverage_pct,
        "binding_all_bed": binding_all_bed,
        "binding_valid_bed": binding_valid_bed,
        "binding_all_count": binding_all_count,
        "binding_valid_count": binding_valid_count,
    }
