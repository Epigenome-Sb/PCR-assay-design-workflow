# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aymane Faham
"""Interactive questions and validation parameters for Workflow 02."""

from __future__ import annotations

import re
from math import ceil, floor, isfinite
from statistics import mean
from typing import Mapping, Sequence


def ask_yes_no(question: str) -> bool:
    while True:
        value = input(f"{question} [y/n]: ").strip().lower()
        if value in {"y", "yes"}:
            return True
        if value in {"n", "no"}:
            return False
        print("Please answer y or n.")


def ask_choice(title: str, choices: list[str]) -> int:
    if not choices:
        raise ValueError("At least one choice must be provided.")

    print(f"\n{title}")
    print("=" * len(title))
    for idx, item in enumerate(choices, start=1):
        print(f"{idx}. {item}")

    while True:
        raw = input("Select an option by number: ").strip()
        try:
            selected = int(raw)
        except ValueError:
            print("Please enter one of the displayed numbers.")
            continue
        if 1 <= selected <= len(choices):
            return selected
        print("Selection outside the available range.")


def ask_int(label: str, minimum: int, maximum: int) -> int:
    if minimum > maximum:
        raise ValueError("Minimum cannot exceed maximum.")

    while True:
        raw = input(f"{label} [{minimum}-{maximum}]: ").strip()
        try:
            value = int(raw)
        except ValueError:
            print("Please enter an integer.")
            continue
        if minimum <= value <= maximum:
            return value
        print(f"Value must be between {minimum} and {maximum}.")


def ask_float(
    label: str,
    minimum: float,
    maximum: float,
    default: float | None = None,
) -> float:
    """Ask a finite numeric value; Enter accepts an explicitly provided default."""
    if minimum > maximum:
        raise ValueError("Minimum cannot exceed maximum.")
    if default is not None and (not isfinite(default) or not minimum <= default <= maximum):
        raise ValueError("Default is outside the allowed range.")

    prompt = f"{label} [{minimum}-{maximum}"
    if default is not None:
        prompt += f"; Enter={default}"
    prompt += "]: "
    while True:
        raw = input(prompt).strip()
        if not raw and default is not None:
            return default
        try:
            value = float(raw)
        except ValueError:
            print("Please enter a numeric value.")
            continue
        if isfinite(value) and minimum <= value <= maximum:
            return value
        print(f"Value must be between {minimum} and {maximum}.")


def scheme_sort_key(name: str) -> tuple[tuple[int, str | int], ...]:
    """Naturally sort IDs: varVAMP_2 before varVAMP_10.

    The type marker ensures safe comparison even when IDs contain different
    arrangements of text and numbers.
    """
    parts = re.split(r"(\d+)", name)
    return tuple(
        (1, int(part)) if part.isdigit() else (0, part.casefold())
        for part in parts
    )


def choose_schemes(schemes: dict[str, dict[str, str]]) -> list[str]:
    """Display assays in natural numerical order; preserve explicit selection order."""
    if not schemes:
        raise ValueError("No VarVAMP assays are available for selection.")
    for scheme, oligos in schemes.items():
        missing = {"LEFT", "RIGHT"} - oligos.keys()
        if missing:
            raise ValueError(f"Incomplete assay {scheme}: missing {', '.join(sorted(missing))}.")

    scheme_names = sorted(schemes, key=scheme_sort_key)

    print("\nAssays to validate")
    print("------------------")
    for idx, scheme in enumerate(scheme_names, start=1):
        print(f"{idx}. {scheme}")
        for role in ("LEFT", "PROBE", "RIGHT"):
            if role in schemes[scheme]:
                sequence = schemes[scheme][role]
                print(f"   {role:<5} ({len(sequence):>2} nt): {sequence}")
    print(f"{len(scheme_names) + 1}. ALL")
    print("Result tables follow the selected assay order. ALL selects every displayed assay.")

    while True:
        raw = input("Select one/multiple numbers (e.g. 1,3) or ALL: ").strip()
        if raw.upper() == "ALL":
            return scheme_names

        try:
            numbers = [int(item.strip()) for item in raw.split(",") if item.strip()]
        except ValueError:
            print("Use numbers separated by commas, e.g. 1,2, or ALL.")
            continue
        if not numbers:
            print("At least one selection is required.")
            continue

        all_option = len(scheme_names) + 1
        if all_option in numbers:
            if len(numbers) > 1:
                print("Choose ALL alone, or specific assay numbers.")
                continue
            return scheme_names

        if any(number < 1 or number > len(scheme_names) for number in numbers):
            print("One or more selected numbers are outside the available range.")
            continue

        selected: list[str] = []
        for number in numbers:
            scheme = scheme_names[number - 1]
            if scheme not in selected:
                selected.append(scheme)
        return selected



def choose_mfeprimer_parameters(
    assay_metadata: Mapping[str, Mapping[str, object]] | None = None,
    selected_schemes: Sequence[str] | None = None,
) -> dict[str, object] | None:
    """Configure per-assay varVAMP Tm and amplicon-size search parameters.

    The automatic mode uses one -t cutoff per pair and a broad per-assay
    MFEprimer -s/-S search range. The user's independent expected-size margin
    is applied AFTER the run, in reporting.py, to annotate predicted products
    without discarding possible off-target amplicons.
    """
    print("\n6. Validation parameters")
    print("========================")

    selected = list(selected_schemes or [])
    available = assay_metadata is not None and bool(selected)
    choices = [
        "Use defaults (0-2000 bp; Tm >=30 °C).",
        "Set custom amplicon size and Tm thresholds.",
    ]
    if available:
        choices.append(
            "Automatic per-primer-pair varVAMP Tm and amplicon size "
            "with independent margins (for any selected assay(s))."
        )

    mode = ask_choice("MFEprimer search filters", choices)
    if mode == 1:
        return None
    if mode == 2:
        min_size = ask_int("Minimum predicted amplicon size (-s)", 0, 100000)
        max_size = ask_int("Maximum predicted amplicon size (-S)", min_size, 100000)
        tm_cutoff = ask_float("Minimum Tm cutoff (-t)", 0.0, 100.0)
        return {
            "min_size": min_size,
            "max_size": max_size,
            "tm_cutoff": tm_cutoff,
        }

    if assay_metadata is None or not selected:
        raise ValueError("Automatic mode requires selected assays and metadata.")
    if len(selected) != len(set(selected)):
        raise ValueError("Duplicate selected assay identifiers.")
    original_tms: dict[str, dict[str, float]] = {}
    expected_sizes: dict[str, int] = {}
    size_sources: dict[str, str] = {}

    # Validate all selected assays BEFORE displaying averages or requesting
    # parameters, so no hidden or mismatched reference data is used.
    for scheme in selected:
        if scheme not in assay_metadata:
            raise ValueError(f"Missing varVAMP metadata for assay {scheme}.")
        info = assay_metadata[scheme]
        pair_tms: dict[str, float] = {}
        for role, field in (
            ("LEFT", "forward_mean_tm"),
            ("RIGHT", "reverse_mean_tm"),
        ):
            value = info.get(field)
            try:
                tm = float(value)  # type: ignore[arg-type]
            except (TypeError, ValueError) as error:
                raise ValueError(
                    f"Missing/invalid varVAMP mean Tm for {scheme} {role}."
                ) from error
            if not isfinite(tm) or not 0 < tm < 100:
                raise ValueError(f"Out-of-range varVAMP Tm for {scheme} {role}: {tm}.")
            pair_tms[role] = tm
        original_tms[scheme] = pair_tms

        raw_length = info.get("amplicon_length")
        if raw_length is None or str(raw_length).strip() == "":
            continue
        try:
            length = int(raw_length)  # type: ignore[arg-type]
        except (TypeError, ValueError) as error:
            raise ValueError(f"Invalid varVAMP amplicon size for {scheme}.") from error
        if not 1 <= length <= 100000:
            raise ValueError(f"Invalid expected amplicon size for {scheme}: {length}.")
        expected_sizes[scheme] = length
        size_sources[scheme] = str(info.get("amplicon_size_source") or "varVAMP design")

    print(f"\nOriginal varVAMP design values — {len(selected)} selected assay(s)")
    print("-" * 85)
    print(
        f"{'Assay':<18} {'LEFT Tm':>9} {'RIGHT Tm':>10} "
        f"{'Pair mean':>10} {'Expected size':>15}"
    )
    print("-" * 85)
    for scheme in selected:
        pair = original_tms[scheme]
        pair_mean = mean(pair.values())
        size_text = (
            f"{expected_sizes[scheme]} bp"
            if scheme in expected_sizes else "NOT AVAILABLE"
        )
        print(
            f"{scheme:<18} {pair['LEFT']:>8.2f}° {pair['RIGHT']:>9.2f}° "
            f"{pair_mean:>9.2f}° {size_text:>15}"
        )

    left_mean = mean(original_tms[s]["LEFT"] for s in selected)
    right_mean = mean(original_tms[s]["RIGHT"] for s in selected)
    pair_mean = mean(mean(original_tms[s].values()) for s in selected)
    print("-" * 85)
    print(
        f"{'Selected mean':<18} {left_mean:>8.2f}° {right_mean:>9.2f}° "
        f"{pair_mean:>9.2f}° "
        + (
            f"{mean(expected_sizes.values()):.1f} bp"
            f" ({len(expected_sizes)}/{len(selected)} known)"
            if expected_sizes else "N/A"
        )
    )
    if expected_sizes:
        print(
            f"Expected amplicon size range: "
            f"{min(expected_sizes.values())}-{max(expected_sizes.values())} bp"
        )
    print(
        f"Primer Tm range (selected): "
        f"{min(tm for pair in original_tms.values() for tm in pair.values()):.2f}-"
        f"{max(tm for pair in original_tms.values() for tm in pair.values()):.2f} °C"
    )

    # Old qPCR design outputs may lack qpcr_design.tsv/amplicons.bed.
    # Never invent missing sizes: require an explicit per-assay value and
    # label its provenance as manual in the manifest/TSV.
    for scheme in selected:
        if scheme not in expected_sizes:
            print(
                f"\nExpected amplicon size for {scheme} is not available "
                "in the varVAMP design files."
            )
            expected_sizes[scheme] = ask_int(
                f"Enter the expected amplicon size for {scheme} (bp)",
                1, 100000,
            )
            size_sources[scheme] = "manual_user_entry"

    if any(src == "manual_user_entry" for src in size_sources.values()):
        print(
            "Mean expected size after manual entries: "
            f"{mean(expected_sizes.values()):.1f} bp"
        )

    print("\nHow to choose the margins")
    print("-------------------------")
    print(
        "Tm margin is a difference in degrees, NOT an absolute Tm or a "
        "laboratory annealing temperature. It is subtracted from the lower "
        "LEFT/RIGHT design Tm for each selected pair."
    )
    print(
        "Size margin: comparison with each expected design length, expressed "
        "as a percentage. This is a report annotation, not an additional "
        "search or coverage-selection filter."
    )
    tm_margin = ask_float(
        "Tm margin (difference in °C; not an absolute Tm)",
        0.0, 30.0, default=10.0,
    )
    size_margin_pct = ask_float(
        "Design-size comparison margin (+/- %, annotation only)",
        0.0, 200.0, default=20.0,
    )

    thresholds: dict[str, float] = {}
    search_min: dict[str, int] = {}
    search_max: dict[str, int] = {}
    allowed_ranges: dict[str, dict[str, int]] = {}
    for scheme in selected:
        expected = expected_sizes[scheme]
        thresholds[scheme] = round(
            max(0.0, min(original_tms[scheme].values()) - tm_margin), 2
        )
        # Broad primer-specific MFEprimer size range: do NOT silently hide
        # products just because they differ from the expected length.
        search_min[scheme] = 0
        search_max[scheme] = max(2000, 2 * expected)
        if search_max[scheme] > 100000:
            raise ValueError(
                f"Broad MFEprimer size range exceeds 100000 bp for {scheme}."
            )
        # Classification tolerance is independent of the search range.
        allowed_ranges[scheme] = {
            "min": max(0, ceil(expected * (1.0 - size_margin_pct / 100.0))),
            "max": floor(expected * (1.0 + size_margin_pct / 100.0)),
        }

    print("\nEffective settings per selected primer pair")
    print("------------------------------------------")
    print(
        f"{'Assay':<18} {'-t (°C)':>9} {'MFEprimer -s/-S':>22} "
        f"{'Size comparison band':>23}"
    )
    for scheme in selected:
        lo, hi = allowed_ranges[scheme]["min"], allowed_ranges[scheme]["max"]
        print(
            f"{scheme:<18} {thresholds[scheme]:>9.2f} "
            f"{f'{search_min[scheme]}-{search_max[scheme]} bp':>22} "
            f"{f'{lo}-{hi} bp':>23}"
        )
    print(
        "The size comparison band only annotates PCR products in reports; "
        "it does NOT restrict MFEprimer or remove off-target products."
    )
    print(
        "The -t cutoff filters hybridization, not laboratory annealing "
        "temperature; genomic-locus matching remains a separate analysis."
    )
    print(
        "VarVAMP and MFEprimer may use different thermodynamic settings. "
        "These user-defined margins are exploratory, not guaranteed "
        "sensitivity/specificity thresholds."
    )
    return {
        "mode": "varvamp_tm_size_per_assay",
        "min_size": min(search_min.values()),
        "max_size": max(search_max.values()),
        "tm_cutoff": min(thresholds.values()),
        "tm_margin": tm_margin,
        "size_margin_percent": size_margin_pct,
        "tm_cutoff_by_scheme": thresholds,
        "tm_reference_by_scheme": original_tms,
        "expected_size_by_scheme": expected_sizes,
        "size_reference_by_scheme": size_sources,
        "min_size_by_scheme": search_min,
        "max_size_by_scheme": search_max,
        "size_tolerance_by_scheme": allowed_ranges,
    }


def choose_coverage_amplicon_filter(
    assay_mode: str = "qpcr",
) -> tuple[int | None, int | None]:
    """Select optional POST-search amplicon-size filtering.

    A generic size filter must not be mistaken for validation of each
    scheme's genomic locus. Unlike the automatic design-size comparison
    band, this optional global filter affects which products are retained
    for coverage. No qPCR-size preset is offered for SINGLE or TILED.
    """
    mode_name = assay_mode.lower()
    if mode_name not in {"single", "qpcr", "tiled"}:
        raise ValueError(f"Unsupported assay mode: {assay_mode}")

    choices = []
    if mode_name == "qpcr":
        choices.append("qPCR range: keep target amplicons from 70 to 250 bp.")
    choices.extend([
        "Enter a custom target-amplicon size range.",
        "Do not apply an additional size filter.",
    ])

    print("This optional post-search filter affects coverage selection, not genomic-locus verification.")
    if mode_name == "tiled":
        print("TILED V/X profiles count distinct selected assays with retained TARGET products.")
    choice = ask_choice("Additional post-search size filter", choices)
    if mode_name == "qpcr" and choice == 1:
        return 70, 250

    custom_choice = 2 if mode_name == "qpcr" else 1
    if choice == custom_choice:
        min_size = ask_int("Minimum target amplicon size", 0, 100000)
        max_size = ask_int("Maximum target amplicon size", min_size, 100000)
        return min_size, max_size

    return None, None
