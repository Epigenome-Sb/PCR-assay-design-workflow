# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aymane Faham
"""Assess cross-primer products and secondary structures in VarVAMP TILED pools.

Run one full MFEprimer 3.x quality-control analysis per physical primer pool.
Each pool FASTA includes ALL LEFT/RIGHT primers of its selected assays, so
MFEprimer can test pairings between different assays in the same reaction.

This module is standalone: it reads a COMPLETED Workflow 02 TILED validation
run and does not change the historical individual-assay coverage results.
Cross-pool mixing is an optional STRESS TEST, not a real two-pool reaction.

Predicted cross-amplicons and dimers are in-silico warnings, not experimental
proof of interference. A zero MFEprimer count is conditional on its filters.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path
from typing import Any

from .fasta import read_fasta, write_fasta
from .mfeprimer import (
    normalize_primer_identifier,
    parse_mfeprimer3_report,
    parse_primer_identity,
)
from .mfeprimer_qc import parse_mfeprimer_secondary_structures
from .run_management import (
    compact_path,
    portable_project_path,
    run_command,
    sanitize_identifier,
    sha256_file,
)


PRODUCT_COLUMNS = [
    "Pool", "Experiment", "AmpID", "HitID", "Primer1", "Primer2",
    "Scheme1", "Scheme2", "Role1", "Role2", "ProductClass",
    "ProductSizeBp", "BindingStatus", "BindingStart1", "BindingEnd1",
    "BindingSpanBp", "ExpectedDesignSizeBp", "ExpectedSizeBandMinBp",
    "ExpectedSizeBandMaxBp", "WithinDesignedSizeBand", "Report",
]
DIMER_COLUMNS = [
    "Pool", "Experiment", "StructureType", "Index", "Oligo1", "Oligo2",
    "Scheme1", "Scheme2", "InteractionClass", "Score", "TmC", "DeltaG",
    "RawBlock",
]
POOL_COLUMNS = [
    "Pool", "Experiment", "Assays", "PrimerSequences", "TmCutoffC",
    "SearchMinBp", "SearchMaxBp", "PotentialProducts", "DesignedPairProducts",
    "SelfPrimingProducts", "CrossAssayProducts", "CrossAssayHitIDs",
    "DesignedProductsInSizeBand", "DesignedProductsOutsideSizeBand",
    "HairpinsReported", "HairpinsParsed", "DimersReported", "DimersParsed",
    "CrossAssayDimersParsed", "StructureDetailsComplete", "CrossAssayAssessment",
    "RawReport",
]
PAIR_COLUMNS = [
    "Pool", "Experiment", "SchemeA", "SchemeB", "CrossAmplicons",
    "UniqueCrossAmpliconHitIDs", "CrossDimersParsed", "DimerClassificationStatus",
]
PARAMETER_COLUMNS = [
    "Pool", "Experiment", "Assays", "InputTmCutoffsC", "TmCutoffC",
    "SearchMinBp", "SearchMaxBp", "PrimerFASTA", "Database",
]


@dataclass(frozen=True)
class PrimerPool:
    name: str
    assays: tuple[str, ...]
    experiment: str  # PHYSICAL_POOL or ALL_POOLS_STRESS_TEST


@dataclass(frozen=True)
class SearchSettings:
    minimum: int
    maximum: int
    tm: float


def _natural_key(value: str) -> tuple[tuple[int, str | int], ...]:
    return tuple(
        (1, int(part)) if part.isdigit() else (0, part.casefold())
        for part in re.split(r"(\d+)", value)
    )


def _load_tsv(path: Path, columns: set[str]) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required file missing: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = columns - set(reader.fieldnames or ())
        if missing:
            raise ValueError(
                f"{path.name}: missing TSV columns: {', '.join(sorted(missing))}"
            )
        return list(reader)


def _save_tsv(path: Path, columns: list[str], rows: list[list[object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(columns)
        for row in rows:
            if len(row) != len(columns):
                raise RuntimeError(
                    f"Bad TSV row in {path.name}: {len(row)} values for "
                    f"{len(columns)} columns"
                )
            writer.writerow(row)


def _resolve(raw: str | Path, root: Path) -> Path:
    path = Path(raw).expanduser()
    return (path if path.is_absolute() else root / path).resolve()


def _load_validation_run(
    run_dir: Path, root: Path
) -> tuple[dict[str, Any], list[str], Path, dict[str, int]]:
    source = run_dir / "validation_manifest.json"
    if not source.is_file():
        raise FileNotFoundError(f"Validation manifest missing: {source}")
    manifest = json.loads(source.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("Validation manifest must be a JSON object")
    if str(manifest.get("parent_design", {}).get("mode", "")).lower() != "tiled":
        raise ValueError("tiled_multiplex.py requires a completed TILED validation")

    selected = manifest.get("selected_assays")
    if (
        not isinstance(selected, list)
        or not selected
        or any(not isinstance(x, str) or not x for x in selected)
        or len(set(selected)) != len(selected)
    ):
        raise ValueError("Invalid selected_assays in validation manifest")

    db_data = manifest.get("validation_database", {})
    db_value = db_data.get("mfeprimer_formatted_fasta")
    if not db_value:
        raise ValueError("Validation manifest lacks mfeprimer_formatted_fasta")
    database = _resolve(str(db_value), root)
    if not database.is_file():
        raise FileNotFoundError(
            "The indexed MFEprimer FASTA from the validation run is missing: "
            f"{database}. Restore the work/ directory or rerun validation."
        )

    original = db_data.get("retained_fasta_permanent") or db_data.get("retained_fasta")
    if not original:
        raise ValueError("Validation manifest lacks a retained FASTA")
    retained = _resolve(str(original), root)
    if not retained.is_file():
        raise FileNotFoundError(f"Retained validation FASTA missing: {retained}")
    sequence_lengths = {name: len(seq) for name, seq in read_fasta(retained)}
    if not sequence_lengths:
        raise ValueError("Retained validation database is empty")

    return manifest, selected, database, sequence_lengths


def _load_pool_assignments(
    run_dir: Path, selected: list[str], include_all: bool
) -> list[PrimerPool]:
    meta = run_dir / "inputs" / "assay_sequences" / "assay_metadata.tsv"
    rows = _load_tsv(meta, {"scheme", "pool"})
    assignment: dict[str, str] = {}
    for row in rows:
        scheme = str(row["scheme"] or "").strip()
        pool = str(row["pool"] or "").strip()
        if not scheme or scheme in assignment:
            raise ValueError(f"Empty or duplicate scheme in {meta}: {scheme!r}")
        if scheme in selected and not pool:
            raise ValueError(
                f"No pool assignment for {scheme}. Physical pool IDs are required "
                "for multiplex QC; they must not be guessed."
            )
        assignment[scheme] = pool

    missing = set(selected) - assignment.keys()
    if missing:
        raise ValueError(f"Missing pool metadata for: {', '.join(sorted(missing))}")

    grouped: dict[str, list[str]] = defaultdict(list)
    for scheme in selected:
        grouped[assignment[scheme]].append(scheme)

    pools = [
        PrimerPool(
            f"pool_{sanitize_identifier(pool, 'Pool ID')}",
            tuple(sorted(schemes, key=_natural_key)),
            "PHYSICAL_POOL",
        )
        for pool, schemes in sorted(grouped.items(), key=lambda item: _natural_key(item[0]))
    ]
    names = [pool.name for pool in pools]
    if len(set(names)) != len(names):
        raise ValueError("Pool names collide after sanitization")

    if include_all and len(grouped) > 1:
        pools.append(
            PrimerPool(
                "all_pools_stress_test",
                tuple(sorted(selected, key=_natural_key)),
                "ALL_POOLS_STRESS_TEST",
            )
        )
    return pools


def _read_assay_primers(
    run_dir: Path, selected: list[str]
) -> dict[str, list[tuple[str, str]]]:
    assay_dir = run_dir / "inputs" / "assay_sequences"
    primers: dict[str, list[tuple[str, str]]] = {}
    for scheme in selected:
        path = assay_dir / "primer_pairs" / f"{scheme}_primers.fasta"
        records = read_fasta(path)
        if len(records) != 2:
            raise ValueError(f"Expected exactly two primers in {path}")
        expected_ids = {f"{scheme}_LEFT", f"{scheme}_RIGHT"}
        if set(name for name, _ in records) != expected_ids:
            raise ValueError(
                f"Primer FASTA labels mismatch for {scheme}: "
                f"expected {sorted(expected_ids)}"
            )
        primers[scheme] = sorted(
            records, key=lambda rec: 0 if rec[0].endswith("_LEFT") else 1
        )
    return primers


def _check_bounds(minimum: int, maximum: int, tm: float, label: str) -> SearchSettings:
    if not 0 <= minimum <= maximum <= 100000:
        raise ValueError(f"Invalid MFEprimer size range for {label}: {minimum}-{maximum}")
    if not math.isfinite(tm) or not 0 <= tm <= 100:
        raise ValueError(f"Invalid MFEprimer -t cutoff for {label}: {tm}")
    return SearchSettings(minimum, maximum, tm)


def _load_search_settings(
    run_dir: Path, selected: list[str], manifest: dict[str, Any]
) -> dict[str, SearchSettings]:
    """Recover exact historical individual per-assay MFEprimer search bounds.

    A pool uses the MINIMUM Tm and the BROADEST size interval of its assays.
    This deliberately avoids hiding cross-assay products at the discovery step.
    """
    file = run_dir / "mfeprimer" / "mfeprimer_tm_parameters.tsv"
    if file.is_file():
        rows = _load_tsv(
            file, {"scheme", "min_size_bp", "max_size_bp", "effective_mfeprimer_tm_cutoff_c"}
        )
        result: dict[str, SearchSettings] = {}
        for row in rows:
            scheme = row["scheme"].strip()
            if scheme in result:
                raise ValueError(f"Duplicate MFEprimer settings for {scheme}")
            try:
                result[scheme] = _check_bounds(
                    int(row["min_size_bp"]),
                    int(row["max_size_bp"]),
                    float(row["effective_mfeprimer_tm_cutoff_c"]),
                    scheme,
                )
            except (TypeError, ValueError) as error:
                raise ValueError(f"Invalid MFEprimer parameters for {scheme}") from error
        missing = set(selected) - result.keys()
        if missing:
            raise ValueError(
                f"Missing per-assay MFEprimer settings for {', '.join(sorted(missing))}"
            )
        return {scheme: result[scheme] for scheme in selected}

    # Compatibility with validations predating mfeprimer_tm_parameters.tsv.
    # Never replace individual thresholds with an arbitrary common value.
    params = manifest.get("mfeprimer_parameters", {})
    mode = str(params.get("mode", "defaults"))
    if mode in {"varvamp_tm_per_assay", "varvamp_tm_size_per_assay"}:
        raise ValueError(
            "This validation used per-assay Tm settings, but its "
            "mfeprimer_tm_parameters.tsv is missing. Restore that file."
        )
    if mode == "defaults":
        shared = SearchSettings(0, 2000, 30.0)
    else:
        try:
            shared = _check_bounds(
                int(params["min_size"]),
                int(params["max_size"]),
                float(params["tm_cutoff"]),
                "validation manifest",
            )
        except (KeyError, TypeError, ValueError) as error:
            raise ValueError("Incomplete MFEprimer parameters in validation manifest") from error
    return {scheme: shared for scheme in selected}


def _load_design_size_bands(
    run_dir: Path, selected: list[str]
) -> dict[str, tuple[int, int | None, int | None]]:
    """Recover reference size and optional size tolerance per designed assay.

    Size tolerance is reported after MFEprimer, never used to suppress a
    predicted amplicon. It does not apply to products from CROSS_ASSAY primers.
    """
    meta_file = run_dir / "inputs" / "assay_sequences" / "assay_metadata.tsv"
    metadata = _load_tsv(meta_file, {"scheme", "amplicon_length"})
    expected: dict[str, int] = {}
    for row in metadata:
        scheme = str(row["scheme"] or "").strip()
        if scheme in expected:
            raise ValueError(f"Duplicate design size for {scheme}")
        length = int(row["amplicon_length"])
        if length <= 0:
            raise ValueError(f"Invalid varVAMP expected size for {scheme}")
        expected[scheme] = length
    missing = set(selected) - expected.keys()
    if missing:
        raise ValueError("Missing varVAMP sizes: " + ", ".join(sorted(missing)))

    bounds: dict[str, tuple[int, int]] = {}
    params_file = run_dir / "mfeprimer" / "mfeprimer_tm_parameters.tsv"
    if params_file.is_file():
        with params_file.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            columns = set(reader.fieldnames or [])
            pair = {"size_margin_min_bp", "size_margin_max_bp"}
            if pair & columns and not pair <= columns:
                raise ValueError("MFEprimer size-margin columns are incomplete")
            if pair <= columns:
                for row in reader:
                    scheme = str(row["scheme"] or "").strip()
                    lo, hi = (str(row[key] or "").strip() for key in
                              ("size_margin_min_bp", "size_margin_max_bp"))
                    if bool(lo) != bool(hi):
                        raise ValueError(f"Incomplete size margin for {scheme}")
                    if lo and scheme in selected:
                        if scheme in bounds:
                            raise ValueError(f"Duplicate size margin for {scheme}")
                        band = (int(lo), int(hi))
                        if not 0 <= band[0] <= expected[scheme] <= band[1]:
                            raise ValueError(f"Invalid size margin for {scheme}: {band}")
                        design_in_params = str(row.get("expected_amplicon_size_bp") or "").strip()
                        if design_in_params and int(design_in_params) != expected[scheme]:
                            raise ValueError(f"Inconsistent expected size for {scheme}")
                        bounds[scheme] = band
    return {
        scheme: (expected[scheme], *bounds.get(scheme, (None, None)))
        for scheme in selected
    }


def _pool_settings(
    pool: PrimerPool, settings: dict[str, SearchSettings]
) -> SearchSettings:
    return SearchSettings(
        min(settings[scheme].minimum for scheme in pool.assays),
        max(settings[scheme].maximum for scheme in pool.assays),
        min(settings[scheme].tm for scheme in pool.assays),
    )


def _resolve_report_primer(
    observed: str, members: set[str], lookup: dict[str, str]
) -> tuple[str, str]:
    scheme, role = parse_primer_identity(observed)
    if scheme is None or role is None:
        raise ValueError(f"Unrecognized MFEprimer primer identity: {observed!r}")
    normalized = normalize_primer_identifier(scheme)
    if normalized not in lookup or lookup[normalized] not in members:
        raise ValueError(
            f"MFEprimer report contains a primer outside its pool: {observed!r}"
        )
    return lookup[normalized], role


def _product_class(scheme_1: str, role_1: str, scheme_2: str, role_2: str) -> str:
    if scheme_1 != scheme_2:
        return "CROSS_ASSAY"
    if {role_1, role_2} == {"LEFT", "RIGHT"}:
        return "DESIGNED_PAIR_ROLE"
    if role_1 == role_2:
        return "SAME_ASSAY_SELF_PRIMING"
    raise ValueError(f"Unknown primer role combination: {role_1} x {role_2}")


def _analyze_one_pool(
    pool: PrimerPool,
    report: Path,
    lookup: dict[str, str],
    sequence_lengths: dict[str, int],
    settings: SearchSettings,
    design_sizes: dict[str, tuple[int, int | None, int | None]],
) -> tuple[
    list[list[object]], list[list[object]], list[list[object]],
    list[list[object]], list[list[object]], dict[str, object]
]:
    """Parse full QC; preserve unknown dimer assignments as unresolved."""
    parsed = parse_mfeprimer3_report(report)
    structure = parse_mfeprimer_secondary_structures(report)
    if not structure["hairpin_section_found"] or not structure["dimer_section_found"]:
        raise RuntimeError(
            f"{pool.name}: MFEprimer full QC is missing hairpin or dimer sections"
        )
    if structure["hairpin_count"] is None or structure["dimer_count"] is None:
        raise RuntimeError(f"Incomplete secondary-structure QC for {pool.name}")
    if len(structure["dimers"]) > int(structure["dimer_count"]):
        raise RuntimeError(f"More dimer details than reported in {pool.name}")
    if len(structure["hairpins"]) > int(structure["hairpin_count"]):
        raise RuntimeError(f"More hairpin details than reported in {pool.name}")
    complete = (
        len(structure["dimers"]) == int(structure["dimer_count"])
        and len(structure["hairpins"]) == int(structure["hairpin_count"])
    )

    products: list[list[object]] = []
    crosses: list[list[object]] = []
    bed: list[list[object]] = []
    dimers: list[list[object]] = []
    class_counts: Counter[str] = Counter()
    cross_hitids: set[str] = set()
    pair_hitids: dict[tuple[str, str], set[str]] = defaultdict(set)
    pair_products: Counter[tuple[str, str]] = Counter()
    pair_dimers: Counter[tuple[str, str]] = Counter()
    cross_dimer_count = 0
    size_band_within = 0
    size_band_outside = 0

    members = set(pool.assays)
    seen_amp_ids: set[int] = set()
    for product in parsed["amplicons"]:
        amp_id = int(product["amp_id"])
        if amp_id in seen_amp_ids:
            raise RuntimeError(f"Duplicate AmpID in {pool.name}: {amp_id}")
        seen_amp_ids.add(amp_id)
        primer1 = str(product["primer_1"])
        primer2 = str(product["primer_2"])
        scheme1, role1 = _resolve_report_primer(primer1, members, lookup)
        scheme2, role2 = _resolve_report_primer(primer2, members, lookup)
        product_class = _product_class(scheme1, role1, scheme2, role2)
        hitid = str(product["hit_id"])
        if hitid not in sequence_lengths:
            raise ValueError(f"Unexpected HitID {hitid!r} in {pool.name} report")
        size = int(product["size"])
        if size <= 0:
            raise ValueError(f"Invalid PCR product length in {pool.name}: Amp_{amp_id}")
        binding_status = str(product["binding_status"])
        start = product.get("binding_start_1based")
        end = product.get("binding_end_1based")
        binding_span = product.get("binding_span_nt")
        if binding_status == "VALIDATED":
            if start is None or end is None or binding_span is None:
                raise RuntimeError(f"Missing binding coordinates for Amp_{amp_id}")
            if not (1 <= int(start) <= int(end) <= sequence_lengths[hitid]):
                raise ValueError(f"Binding coordinates outside {hitid} for Amp_{amp_id}")
        class_counts[product_class] += 1
        expected_size: object = ""
        low: object = ""
        high: object = ""
        size_match = "NOT_APPLICABLE"
        if product_class == "DESIGNED_PAIR_ROLE":
            expected, min_band, max_band = design_sizes[scheme1]
            expected_size = expected
            if min_band is not None and max_band is not None:
                low, high = min_band, max_band
                size_match = "YES" if min_band <= size <= max_band else "NO"
                if size_match == "YES":
                    size_band_within += 1
                else:
                    size_band_outside += 1
            else:
                size_match = "NOT_SET"

        row: list[object] = [
            pool.name, pool.experiment, amp_id, hitid, primer1, primer2,
            scheme1, scheme2, role1, role2, product_class, size,
            binding_status, start if start is not None else "",
            end if end is not None else "",
            binding_span if binding_span is not None else "",
            expected_size, low, high, size_match,
            portable_project_path(report),
        ]
        products.append(row)
        if product_class == "CROSS_ASSAY":
            crosses.append(row)
            cross_hitids.add(hitid)
            pair = tuple(sorted((scheme1, scheme2), key=_natural_key))
            pair_products[pair] += 1
            pair_hitids[pair].add(hitid)
            if binding_status == "VALIDATED":
                bed.append([
                    hitid, int(start) - 1, int(end),
                    f"{pool.name}|{scheme1}x{scheme2}|Amp_{amp_id}", 0, ".",
                ])

    for kind, items in (("HAIRPIN", structure["hairpins"]), ("DIMER", structure["dimers"])):
        for item in items:
            oligo1 = str(item["oligo_1"] or "")
            oligo2 = str(item["oligo_2"] or "")
            scheme1 = scheme2 = ""
            interaction = "UNRESOLVED"
            try:
                if oligo1:
                    scheme1, _ = _resolve_report_primer(oligo1, members, lookup)
                if kind == "HAIRPIN":
                    interaction = "SINGLE_PRIMER" if scheme1 else "UNRESOLVED"
                elif oligo2:
                    scheme2, _ = _resolve_report_primer(oligo2, members, lookup)
                    interaction = "CROSS_ASSAY" if scheme1 != scheme2 else "SAME_ASSAY"
            except ValueError:
                interaction = "UNRESOLVED"

            if kind == "DIMER" and interaction == "CROSS_ASSAY":
                cross_dimer_count += 1
                pair = tuple(sorted((scheme1, scheme2), key=_natural_key))
                pair_dimers[pair] += 1
            dimers.append([
                pool.name, pool.experiment, kind, item["index"], oligo1,
                oligo2, scheme1, scheme2, interaction,
                item["score"] if item["score"] is not None else "",
                item["tm_c"] if item["tm_c"] is not None else "",
                item["delta_g"] if item["delta_g"] is not None else "",
                item["raw_block"],
            ])

    all_dimers_classified = all(
        row[8] != "UNRESOLVED" for row in dimers if row[2] == "DIMER"
    )
    dimer_detail_complete = (
        int(structure["dimer_count"]) == len(structure["dimers"])
        and all_dimers_classified
    )
    pairs_out: list[list[object]] = []
    for scheme_a, scheme_b in combinations(pool.assays, 2):
        key = tuple(sorted((scheme_a, scheme_b), key=_natural_key))
        pairs_out.append([
            pool.name, pool.experiment, *key,
            pair_products[key], len(pair_hitids[key]),
            pair_dimers[key] if dimer_detail_complete else "",
            "COMPLETE" if dimer_detail_complete else "INCOMPLETE_OR_UNRESOLVED",
        ])

    report_summary: dict[str, object] = {
        "pool": pool.name,
        "experiment": pool.experiment,
        "assays": list(pool.assays),
        "potential_products": len(products),
        "cross_amplicons": len(crosses),
        "cross_amplicon_hitids": len(cross_hitids),
        "designed_products_in_size_band": size_band_within,
        "designed_products_outside_size_band": size_band_outside,
        "hairpins_reported": int(structure["hairpin_count"]),
        "hairpins_parsed": len(structure["hairpins"]),
        "dimers_reported": int(structure["dimer_count"]),
        "dimers_parsed": len(structure["dimers"]),
        "cross_dimers_parsed": cross_dimer_count,
        "dimer_classification_complete": dimer_detail_complete,
        "structure_details_complete": complete and dimer_detail_complete,
        "cross_assay_assessment": (
            "ASSESSED_BY_MFEPRIMER" if len(pool.assays) > 1
            else "NOT_APPLICABLE_ONLY_ONE_ASSAY"
        ),
        "product_class_counts": dict(class_counts),
        "mfeprimer_search": {
            "min_size": settings.minimum,
            "max_size": settings.maximum,
            "tm_cutoff": settings.tm,
        },
        "raw_report": portable_project_path(report),
    }
    return products, crosses, dimers, bed, pairs_out, report_summary


def run_tiled_multiplex(
    validation_run: Path,
    *,
    project_root: Path | None = None,
    output_dir: Path | None = None,
    include_all_pools: bool = False,
    threads: int = 4,
    plan_only: bool = False,
) -> dict[str, object]:
    """Full, independent TILED multiplex QC, one complete MFEprimer run per pool.

    The current MFEprimer 3.1 full-QC command has no thread flag. ``threads``
    is preserved as a future-facing CLI parameter but is not passed to it.
    No conclusions are drawn for interactions between different physical pools.
    """
    if threads < 1:
        raise ValueError("Threads must be positive")
    run_dir = validation_run.expanduser().resolve()
    root = (project_root or Path.cwd()).expanduser().resolve()
    output = (output_dir or run_dir / "tiled_multiplex").expanduser().resolve()

    manifest, selected, database, sequences = _load_validation_run(run_dir, root)
    pools = _load_pool_assignments(run_dir, selected, include_all_pools)
    primers = _read_assay_primers(run_dir, selected)
    individually = _load_search_settings(run_dir, selected, manifest)
    design_sizes = _load_design_size_bands(run_dir, selected)
    known = {normalize_primer_identifier(scheme): scheme for scheme in selected}
    if len(known) != len(selected):
        raise ValueError("Primer scheme names collide after normalization")

    plans: list[tuple[PrimerPool, SearchSettings, Path, Path, list[tuple[str, str]]]] = []
    for pool in pools:
        settings = _pool_settings(pool, individually)
        pool_dir = output / pool.name
        fasta = pool_dir / "primers.fasta"
        report = pool_dir / "mfeprimer_full_qc.txt"
        records = [item for scheme in pool.assays for item in primers[scheme]]
        if len(records) != 2 * len(pool.assays):
            raise RuntimeError(f"Incomplete primers for {pool.name}")
        plans.append((pool, settings, fasta, report, records))

    print("\nTILED multiplex validation plan")
    print("-------------------------------")
    print(f"Validation run   : {compact_path(run_dir)}")
    print(f"Validation FASTA : {compact_path(database)}")
    print(f"Selected assays  : {len(selected)}")
    print(f"Physical pools   : {sum(pool.experiment == 'PHYSICAL_POOL' for pool in pools)}")
    for pool, settings, _, _, records in plans:
        print(
            f"{pool.name}: {len(pool.assays)} assay(s), {len(records)} primer records, "
            f"Tm >= {settings.tm:g} °C, size {settings.minimum}-{settings.maximum} bp; "
            f"{pool.experiment}"
        )
    print(
        "Within each pool, the lowest individual Tm cutoff and widest size "
        "limits are used to expose possible cross-assay products."
    )
    if plan_only:
        print("PLAN ONLY: no MFEprimer command executed and no output files written.")
        return {"executed": False, "pools": pools, "output_dir": output}

    # Refuse to silently overwrite a previous set of scientific predictions.
    for _, _, _, report, _ in plans:
        if report.exists():
            raise FileExistsError(
                f"Multiplex report already exists: {report}. "
                "Specify another --output-dir for a fresh run."
            )
    if (output / "tiled_multiplex_summary.json").exists():
        raise FileExistsError(
            f"Previous multiplex summary exists in {output}; use another --output-dir."
        )

    all_products: list[list[object]] = []
    cross_products: list[list[object]] = []
    all_structures: list[list[object]] = []
    all_bed: list[list[object]] = []
    all_pairs: list[list[object]] = []
    summaries: list[dict[str, object]] = []
    parameter_rows: list[list[object]] = []

    for pool, settings, primer_fasta, report, records in plans:
        primer_fasta.parent.mkdir(parents=True, exist_ok=True)
        write_fasta(primer_fasta, records)
        command = [
            "mfeprimer", "-i", str(primer_fasta), "-d", str(database),
            "-o", str(report), "-s", str(settings.minimum),
            "-S", str(settings.maximum), "-t", str(settings.tm),
        ]
        print(f"Running full MFEprimer multiplex QC: {pool.name}")
        run_command(command)
        if not report.is_file():
            other = Path(str(report) + ".spec.tsv")
            if other.is_file():
                raise RuntimeError(
                    "MFEprimer produced only a .spec.tsv file; the existing "
                    "full-QC parser needs the legacy text report."
                )
            raise RuntimeError(f"MFEprimer did not produce the expected report: {report}")

        products, crosses, structures, bed, pairs_out, summary = _analyze_one_pool(
            pool, report, known, sequences, settings, design_sizes
        )
        summary["input_primers_fasta"] = portable_project_path(primer_fasta)
        summary["input_primers_sha256"] = sha256_file(primer_fasta)
        summary["raw_report_sha256"] = sha256_file(report)
        all_products.extend(products)
        cross_products.extend(crosses)
        all_structures.extend(structures)
        all_bed.extend(bed)
        all_pairs.extend(pairs_out)
        summaries.append(summary)
        parameter_rows.append([
            pool.name, pool.experiment, ",".join(pool.assays),
            ",".join(str(individually[s].tm) for s in pool.assays),
            settings.tm, settings.minimum, settings.maximum,
            portable_project_path(primer_fasta), portable_project_path(database),
        ])
        print(
            f"  Predicted products: {len(products)}; "
            f"cross-assay: {len(crosses)}; "
            f"dimers: {summary['dimers_reported']} "
            f"(cross identified: {summary['cross_dimers_parsed']}, "
            f"details complete: {summary['dimer_classification_complete']})"
        )

    output.mkdir(parents=True, exist_ok=True)
    product_tsv = output / "multiplex_products.tsv"
    cross_tsv = output / "multiplex_cross_amplicons.tsv"
    structures_tsv = output / "multiplex_secondary_structures.tsv"
    pair_tsv = output / "multiplex_pairwise_interactions.tsv"
    pool_tsv = output / "multiplex_pool_summary.tsv"
    parameter_tsv = output / "multiplex_search_parameters.tsv"
    cross_bed = output / "multiplex_cross_amplicons_local.bed"
    summary_json = output / "tiled_multiplex_summary.json"

    _save_tsv(product_tsv, PRODUCT_COLUMNS, all_products)
    _save_tsv(cross_tsv, PRODUCT_COLUMNS, cross_products)
    _save_tsv(structures_tsv, DIMER_COLUMNS, all_structures)
    _save_tsv(pair_tsv, PAIR_COLUMNS, all_pairs)
    _save_tsv(parameter_tsv, PARAMETER_COLUMNS, parameter_rows)
    _save_tsv(pool_tsv, POOL_COLUMNS, [
        [
            summary["pool"], summary["experiment"], ",".join(summary["assays"]),
            2 * len(summary["assays"]), summary["mfeprimer_search"]["tm_cutoff"],
            summary["mfeprimer_search"]["min_size"],
            summary["mfeprimer_search"]["max_size"],
            summary["potential_products"],
            summary["product_class_counts"].get("DESIGNED_PAIR_ROLE", 0),
            summary["product_class_counts"].get("SAME_ASSAY_SELF_PRIMING", 0),
            summary["cross_amplicons"], summary["cross_amplicon_hitids"],
            summary["designed_products_in_size_band"],
            summary["designed_products_outside_size_band"],
            summary["hairpins_reported"], summary["hairpins_parsed"],
            summary["dimers_reported"], summary["dimers_parsed"],
            summary["cross_dimers_parsed"]
            if summary["dimer_classification_complete"] else "",
            "YES" if summary["structure_details_complete"] else "NO",
            summary["cross_assay_assessment"], summary["raw_report"],
        ]
        for summary in summaries
    ])
    with cross_bed.open("w", encoding="utf-8", newline="") as handle:
        csv.writer(handle, delimiter="\t").writerows(all_bed)

    result = {
        "schema_version": 1,
        "stage": "tiled_multiplex",
        "executed": True,
        "selected_assays": selected,
        "physical_pools_only": not include_all_pools,
        "pool_summaries": summaries,
        "validation_database": portable_project_path(database),
        "validation_database_sha256": sha256_file(database),
        "outputs": {
            "products": portable_project_path(product_tsv),
            "cross_amplicons": portable_project_path(cross_tsv),
            "secondary_structures": portable_project_path(structures_tsv),
            "pairwise_interactions": portable_project_path(pair_tsv),
            "pool_summary": portable_project_path(pool_tsv),
            "search_parameters": portable_project_path(parameter_tsv),
            "cross_amplicons_local_bed": portable_project_path(cross_bed),
        },
        "limitations": [
            "Full MFEprimer FASTA QC evaluates all primer combinations present in each pool.",
            "The pooled -t cutoff is the lowest of its individual assay cutoffs; "
            "pooled target-product counts are not directly comparable to stricter single-pair runs.",
            "Dimer/hairpin counts depend on MFEprimer default structural thresholds.",
            "A nonzero dimer report with incomplete parsed details cannot support a zero "
            "cross-dimer conclusion; inspect the original MFEprimer report.",
            "Designed-pair primer roles do not prove genomic locus specificity.",
            "This module does not calculate genomic breadth or recovery of partial genomes.",
            "Cross-pool stress-test results do not represent an actual separate-pool protocol.",
            "All findings are in-silico predictions, not experimental confirmation.",
        ],
    }
    summary_json.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"Multiplex QC complete: {len(summaries)} analysis run(s)")
    print(f"Results: {compact_path(output)}")
    return {
        "executed": True,
        "output_dir": output,
        "products": product_tsv,
        "cross_amplicons": cross_tsv,
        "structures": structures_tsv,
        "pairwise_interactions": pair_tsv,
        "pool_summary": pool_tsv,
        "search_parameters": parameter_tsv,
        "cross_amplicons_bed": cross_bed,
        "summary": summary_json,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--validation-run", type=Path, required=True,
        help="Completed results/<project>/validation/<run_id> directory",
    )
    parser.add_argument(
        "--project-root", type=Path, default=Path.cwd(),
        help="Repository root for relative manifest paths (default: cwd)",
    )
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument(
        "--include-all-pools", action="store_true",
        help="Also simulate all physical pools together (diagnostic stress test only)",
    )
    parser.add_argument(
        "--plan-only", action="store_true",
        help="Display pool membership and parameters without running MFEprimer",
    )
    parser.add_argument(
        "--threads", type=int, default=4,
        help="Reserved for later analysis; full MFEprimer 3.1 QC has no -threads flag",
    )
    args = parser.parse_args(argv)
    try:
        run_tiled_multiplex(
            args.validation_run,
            project_root=args.project_root,
            output_dir=args.output_dir,
            include_all_pools=args.include_all_pools,
            plan_only=args.plan_only,
            threads=args.threads,
        )
    except (OSError, ValueError, RuntimeError, KeyError, json.JSONDecodeError) as error:
        parser.exit(1, f"ERROR: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
