# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 Aymane Faham
"""Workflow 02: in silico validation of VarVAMP assays."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from pathlib import Path

from . import run_management as _run_management
from .database import (
    choose_sequence_length_filter,
    choose_target_database,
    ensure_validation_tools_available,
    format_target_database_for_mfeprimer,
    index_target_database,
)
from .design_inputs import (
    choose_design_run,
    find_qpcr_oligos,
    load_varvamp_assay_metadata,
    load_varvamp_qpcr_tm_metadata,
    prepare_single_or_tiled_files,
    prepare_varvamp_files,
)
from .fasta import fasta_statistics
from .questions import (
    ask_yes_no,
    choose_coverage_amplicon_filter,
    choose_mfeprimer_parameters,
    choose_schemes,
)
from .reporting import run_mfeprimer_pairs
from .run_management import (
    available_cpu_threads,
    automatic_thread_count,
    compact_path,
    log_line,
    portable_project_path,
    resolve_validation_run_directories,
    write_assay_manifest,
    write_validation_database_summary,
    write_validation_manifest,
)


def parse_cli(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Mode-aware in silico validation of VarVAMP SINGLE, QPCR or TILED "
            "assay designs with MFEprimer and, for QPCR, BLAST+ probe analysis."
        )
    )
    parser.add_argument(
        "--design-manifest",
        type=Path,
        default=None,
        help=(
            "Workflow 01 assay_design_manifest.json. When omitted, completed "
            "design runs under results/<project>/design/<run_id>/ are listed."
        ),
    )
    parser.add_argument(
        "--validation-db",
        type=Path,
        default=None,
        help=(
            "Validation FASTA. When omitted, FASTA files under data/validation/ "
            "are listed."
        ),
    )
    parser.add_argument(
        "--run-id",
        type=str,
        default=None,
        help="Optional validation run identifier; default is a local timestamp.",
    )
    parser.add_argument(
        "--workdir",
        type=Path,
        default=None,
        help=(
            "Optional exact work directory override. Default: "
            "work/<project>/validation/<run_id>/"
        ),
    )
    parser.add_argument(
        "--results",
        type=Path,
        default=None,
        help=(
            "Optional exact results directory override. Default: "
            "results/<project>/validation/<run_id>/"
        ),
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=None,
        help=(
            "CPU threads for tools that expose a thread option. If omitted, "
            "the workflow detects the logical CPU threads available to the "
            "process and keeps two threads free when possible."
        ),
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Show external commands and detailed paths in the terminal.",
    )
    tiled = parser.add_mutually_exclusive_group()
    tiled.add_argument(
        "--tiled-individual", dest="tiled_individual", action="store_true",
        help="Generate the individual TILED report (enabled by default for TILED runs).",
    )
    tiled.add_argument(
        "--skip-tiled-individual", dest="tiled_individual", action="store_false",
        help="Stop after the historical primer-pair validation; defer the individual report.",
    )
    parser.set_defaults(tiled_individual=None)
    parser.add_argument(
        "--tiled-individual-images", action="store_true",
        help="Also export individual genome map images; implies --tiled-individual.",
    )
    parser.add_argument(
        "--tiled-postprocess-run", type=Path, default=None,
        help="Postprocess an existing completed TILED validation; do not rerun PCR validation.",
    )
    cli = parser.parse_args(argv)
    if cli.tiled_individual_images:
        if cli.tiled_individual is False:
            parser.error("--tiled-individual-images conflicts with --skip-tiled-individual")
        cli.tiled_individual = True
    if cli.tiled_postprocess_run is not None:
        if cli.tiled_individual is False or any(
            value is not None for value in (
                cli.design_manifest, cli.validation_db, cli.run_id,
                cli.workdir, cli.results, cli.threads,
            )
        ):
            parser.error("--tiled-postprocess-run is only for existing validation results")
    return cli


def run_tiled_individual_postprocessing(
    validation_run: Path, *, individual_images: bool = False,
) -> dict[str, Path]:
    """Orchestrate the existing individual predicted-product audit and reports.

    No new PCR search or design is performed here. The source manifest is
    finalized before these steps and is never rewritten afterward. Completed
    intermediate artifacts are reused only through the existing readers.
    """
    from .run_management import sha256_file
    from .tiled_mapping import run_individual_alignment
    from .tiled_visualization import load_individual_alignment, run_tiled_visualization
    from .reporting import (
        format_tiled_pcr_recovery,
        read_tiled_pcr_recovery,
        write_tiled_individual_report,
    )

    run = validation_run.expanduser().resolve()
    manifest = run / "validation_manifest.json"
    original_hash = sha256_file(manifest)
    metadata = json.loads(manifest.read_text(encoding="utf-8"))
    if not isinstance(metadata, dict):
        raise ValueError("Invalid validation manifest.")
    parent = metadata.get("parent_design")
    if not isinstance(parent, dict) or str(parent.get("mode", "")).lower() != "tiled":
        raise ValueError("Individual postprocessing requires a completed TILED validation.")
    selected = metadata.get("selected_assays")
    if (not isinstance(selected, list) or not selected
            or not all(isinstance(name, str) and name for name in selected)
            or len(selected) != len(set(selected))):
        raise ValueError("Invalid selected assays in the validation manifest.")

    alignment_dir = run / "tiled_individual_alignment"
    visualization_dir = run / "tiled_individual_visualization"
    report_dir = run / "tiled_individual_reporting"
    if report_dir.exists():
        raise FileExistsError(
            f"Individual report directory already exists: {report_dir}. "
            "No existing report will be overwritten."
        )
    if visualization_dir.exists() and individual_images:
        if not (visualization_dir / "individual_genomes").is_dir():
            raise FileExistsError(
                "Existing visualization has no individual image directory. "
                "Use the standalone visualization command with a fresh --output-dir."
            )

    print("\nTILED post-validation — individual predicted products")
    print("====================================================")
    print("Common design reference / consensus: NOT USED")
    # Report the original PCR results first, even if no products can later be
    # assigned unique coordinates. No new prediction or filtering is done.
    recovery, recovery_hashes = read_tiled_pcr_recovery(run)
    if recovery_hashes.get(manifest) != original_hash:
        raise RuntimeError("Validation manifest changed during PCR recovery.")
    print("\n" + "\n".join(format_tiled_pcr_recovery(recovery)))
    print("\nIndividual genome mapping and PDF")
    print("---------------------------------")
    if alignment_dir.exists():
        print("Individual alignment artifacts: checking existing output")
        load_individual_alignment(alignment_dir, selected, manifest)
    else:
        run_individual_alignment(run, compact=True)

    if visualization_dir.exists():
        print("Individual visualization artifacts: reuse subject to report verification")
        if not (visualization_dir / "tiled_visualization_summary.json").is_file():
            raise FileNotFoundError(
                f"Incomplete existing visualization: {visualization_dir}. "
                "Keep the original files and use a fresh standalone output directory."
            )
    else:
        run_tiled_visualization(
            run, individual_only=True, individual_images=individual_images,
        )

    if sha256_file(manifest) != original_hash:
        raise RuntimeError("Validation manifest changed during postprocessing.")
    if any(sha256_file(path) != digest for path, digest in recovery_hashes.items()):
        raise RuntimeError("The displayed PCR recovery inputs changed during postprocessing.")

    # The reporter checks the alignment tables and visualization provenance.
    reports = write_tiled_individual_report(
        run, individual_dir=alignment_dir, visualization_dir=visualization_dir,
        show_recovery=False,
    )
    if sha256_file(manifest) != original_hash:
        raise RuntimeError("Validation manifest changed during reporting.")

    print("\nTILED post-validation completed")
    print(f"Genome summary  : {compact_path(reports['genome_summary'])}")
    print(f"Recovery profiles: {compact_path(reports['recovery_profiles'])}")
    print(f"Individual maps : {compact_path(visualization_dir / 'individual_genome_mapping.pdf')}")
    print(f"Final report    : {compact_path(reports['report'])}")
    print("Multiplex QC and experimental sequencing: not assessed by these steps.")
    return reports


def _run_requested_tiled_postprocessing(
    validation_run: Path, *, individual_images: bool,
) -> int:
    try:
        run_tiled_individual_postprocessing(
            validation_run, individual_images=individual_images,
        )
    except (OSError, ValueError, RuntimeError, KeyError, TypeError, ImportError,
            KeyboardInterrupt) as error:
        message = (
            "Post-validation processing did not complete. The original "
            f"validation and existing output files are preserved. Detail: {error}"
        )
        print(f"\nERROR: {message}", file=sys.stderr)
        log_line(message)
        return 1
    return 0


def main(argv: list[str] | None = None) -> int:
    cli = parse_cli(argv)
    _run_management.VERBOSE = bool(cli.verbose)

    if cli.tiled_postprocess_run is not None:
        # No design selection, database preparation, indexing or PCR validation.
        # Do not reuse the logger from a preceding run in the same process.
        _run_management.VALIDATION_LOG = None
        return _run_requested_tiled_postprocessing(
            cli.tiled_postprocess_run, individual_images=cli.tiled_individual_images,
        )

    try:
        cpu_threads = available_cpu_threads()
        if cli.threads is None:
            cli.threads = automatic_thread_count(cpu_threads)
            thread_selection = "automatic"
        else:
            thread_selection = "manual"

        if cli.threads <= 0:
            raise ValueError("--threads must be greater than zero.")

        if cli.threads > cpu_threads:
            print(
                f"Warning: --threads={cli.threads} exceeds the "
                f"{cpu_threads} logical CPU threads currently available."
            )

        (
            assay_mode,
            result_dir,
            design_manifest_path,
            design_manifest,
            project_name,
            design_run_id,
        ) = choose_design_run(cli.design_manifest)

        if assay_mode != "tiled" and cli.tiled_individual is True:
            raise ValueError("--tiled-individual is only applicable to TILED designs.")

        run_id, workdir, results_dir = resolve_validation_run_directories(
            cli,
            project_name,
        )

        assay_inputs_dir = workdir / "assay_inputs"
        database_workdir = workdir / "database"
        inputs_results_dir = results_dir / "inputs"
        database_results_dir = results_dir / "database"
        mfeprimer_results_dir = results_dir / "mfeprimer"
        probe_results_dir = results_dir / "probe_blast"
        summary_results_dir = results_dir / "summary"

        # Prepare only directories needed before the external analysis begins.
        # reporting.py manages MFEprimer/BLAST/coverage result directories.
        for directory in (assay_inputs_dir, database_workdir, inputs_results_dir):
            directory.mkdir(parents=True, exist_ok=True)

        _run_management.VALIDATION_LOG = results_dir / "validation.log"
        _run_management.VALIDATION_LOG.write_text(
            "VarVAMP in silico validation log\n"
            f"Project: {project_name}\n"
            f"Validation run ID: {run_id}\n"
            f"Parent design run ID: {design_run_id}\n"
            f"Design manifest: {compact_path(design_manifest_path)}\n"
            f"CPU threads available: {cpu_threads}\n"
            f"Workflow threads: {cli.threads} ({thread_selection})\n"
            f"SeqKit formatting threads: {min(cli.threads, 4)}\n"
            f"BLAST threads: {cli.threads if assay_mode == 'qpcr' else 'N/A'}\n",
            encoding="utf-8",
        )

        print("╔══════════════════════════════════════════════╗")
        print("║       VarVAMP IN SILICO VALIDATION          ║")
        print("╚══════════════════════════════════════════════╝")
        print(f"Project     : {project_name}")
        print(f"Design run  : {design_run_id}")
        print(f"Valid. run  : {run_id}")
        print(f"Mode        : {assay_mode.upper()}")
        print(f"Work        : {compact_path(workdir)}")
        print(f"Results     : {compact_path(results_dir)}")
        print(f"CPU         : {cpu_threads} logical threads available")
        print(
            f"Threads     : {cli.threads} used where supported "
            f"({thread_selection})"
        )
        print(
            "Flow: design manifest -> validation database -> length filter -> "
            "formatting -> indexing -> MFEprimer full QC -> coverage"
        )

        # Preserve the exact parent design manifest in this validation run.
        shutil.copy2(
            design_manifest_path,
            inputs_results_dir / "assay_design_manifest.json",
        )

        assay_metadata: dict[str, dict[str, int | float | str | None]] = {}
        if assay_mode == "qpcr":
            oligos_file = find_qpcr_oligos(result_dir)
            schemes = prepare_varvamp_files(oligos_file, assay_inputs_dir)
            # A legacy qPCR run may contain oligos.fasta without the native
            # qpcr_primers.tsv. Keep default/manual modes usable in that case,
            # but never invent the Tm needed by automatic option 3.
            try:
                assay_metadata = load_varvamp_qpcr_tm_metadata(result_dir, schemes)
            except FileNotFoundError:
                print(
                    "Warning: qpcr_primers.tsv is missing; automatic varVAMP Tm "
                    "cannot be offered for this qPCR design run."
                )
            if assay_metadata:
                # Preserve the exact varVAMP qPCR primer Tm used by option 3.
                tm_file = assay_inputs_dir / "assay_tm_metadata.tsv"
                with tm_file.open("w", encoding="utf-8", newline="") as handle:
                    writer = csv.writer(handle, delimiter="\t")
                    writer.writerow([
                        "scheme", "left_mean_tm_c", "right_mean_tm_c",
                        "expected_amplicon_size_bp", "tm_source", "size_source",
                    ])
                    for name, info in assay_metadata.items():
                        writer.writerow([
                            name, info["forward_mean_tm"], info["reverse_mean_tm"],
                            info.get("amplicon_length") or "", info["tm_source"],
                            info.get("amplicon_size_source", "missing"),
                        ])
        elif assay_mode in {"single", "tiled"}:
            schemes = prepare_single_or_tiled_files(
                result_dir,
                assay_inputs_dir,
                assay_mode,
            )
            # Read metadata from the original varVAMP output, not from
            # display names. The preparation step also saves a TSV sidecar.
            assay_metadata = load_varvamp_assay_metadata(result_dir)
        else:
            raise RuntimeError(f"Unsupported VarVAMP mode: {assay_mode}")

        write_assay_manifest(
            inputs_results_dir / "assay_manifest.tsv",
            assay_mode,
            schemes,
        )
        selected_schemes = choose_schemes(schemes)

        # All three design modes supply varVAMP primer Tm. QPCR reads its
        # separate qpcr_primers.tsv rather than deriving Tm from oligos.fasta.
        if assay_metadata:
            missing = set(selected_schemes) - assay_metadata.keys()
            if missing:
                raise ValueError(
                    "Missing varVAMP metadata for selected assays: "
                    + ", ".join(sorted(missing))
                )

        # Keep all exact primer/probe FASTA and varVAMP metadata files.
        permanent_assay_inputs = inputs_results_dir / "assay_sequences"
        shutil.copytree(assay_inputs_dir, permanent_assay_inputs)

        ensure_validation_tools_available(assay_mode)
        original_database = choose_target_database(cli.validation_db)
        raw_stats = fasta_statistics(original_database)

        print("\nRaw database summary")
        print("--------------------")
        print(f"FASTA        : {compact_path(original_database)}")
        print(f"Sequences    : {raw_stats['sequences']}")
        print(f"Length       : {raw_stats['min_length']}-{raw_stats['max_length']} nt")
        print(f"Mean length  : {raw_stats['mean_length']:.2f} nt")
        print(f"Median length: {raw_stats['median_length']:.2f} nt")
        print(f"Ambiguous    : {raw_stats['ambiguous']}")

        if not ask_yes_no("Use this FASTA as the source validation database?"):
            print("Validation cancelled.")
            return 0

        filtered_database, length_filter_description, filtered_stats = (
            choose_sequence_length_filter(
                original_database,
                database_workdir,
            )
        )

        database = format_target_database_for_mfeprimer(
            filtered_database,
            database_workdir,
            cli.threads,
        )
        index_info = index_target_database(database)

        # Always preserve the actual FASTA used in validation. This includes
        # no-filter runs, whose input might be an external/transient file.
        # Preserve the existing filtered/ path for previously filtered runs.
        database_results_dir.mkdir(parents=True, exist_ok=True)
        filtered = filtered_database.resolve() != original_database.resolve()
        persistent_subdir = "filtered" if filtered else "retained"
        persistent_dir = database_results_dir / persistent_subdir
        persistent_dir.mkdir(parents=True, exist_ok=True)
        permanent_retained_database = persistent_dir / filtered_database.name
        if permanent_retained_database.resolve() != filtered_database.resolve():
            shutil.copy2(filtered_database, permanent_retained_database)

        write_validation_database_summary(
            database_results_dir / "validation_database.tsv",
            source_database=original_database,
            source_stats=raw_stats,
            filter_description=length_filter_description,
            retained_database=filtered_database,
            retained_stats=filtered_stats,
            formatted_database=database,
        )

        # The automatic mode applies a different -t to each selected primer
        # pair in SINGLE, QPCR and TILED, with a user-configurable Tm margin.
        parameters = choose_mfeprimer_parameters(
            assay_metadata=assay_metadata if assay_metadata else None,
            selected_schemes=selected_schemes if assay_metadata else None,
        )

        # In option 3, the user has ALREADY selected the post-search size
        # tolerance independently for each assay. Asking again for a global
        # size filter would be redundant and could silently change PCR
        # coverage. Retain all size classes for scientific inspection.
        automatic_tm_size = bool(
            parameters is not None
            and parameters.get("mode") == "varvamp_tm_size_per_assay"
        )
        if automatic_tm_size:
            min_target_size = None
            max_target_size = None
            print("\nTarget-amplicon extraction filter")
            print("=================================")
            print("Automatic per-assay size tolerance already configured.")
            print("No additional GLOBAL size filter is applied.")
            print(
                "Unexpected products remain in the reports. The individual "
                "size margins annotate results; they do not exclude products "
                "or redefine historical PCR coverage."
            )
        else:
            # Keep the historical optional global size-filter choice for
            # default and manually configured MFEprimer searches.
            min_target_size, max_target_size = choose_coverage_amplicon_filter(
                assay_mode
            )
        total_target_sequences = int(filtered_stats["sequences"])

        print("\n7. Validation plan")
        print("==================")
        print(f"Project           : {project_name}")
        print(f"Parent design run : {design_run_id}")
        print(f"Validation run    : {run_id}")
        print(f"Mode              : {assay_mode.upper()}")
        print(f"Source database   : {compact_path(original_database)}")
        print(f"Length filter     : {length_filter_description}")
        print(
            f"Validation set    : {filtered_database.name} "
            f"(N={total_target_sequences})"
        )
        print(f"Permanent FASTA   : {compact_path(permanent_retained_database)}")
        print(f"MFEprimer FASTA   : {compact_path(database)}")
        print(
            f"MFEprimer index   : {index_info['status']} "
            f"({index_info['detail']})"
        )
        print(f"Assays            : {', '.join(selected_schemes)}")
        print(
            f"CPU threads       : {cli.threads} for BLAST/supported tools; "
            f"SeqKit formatting uses {min(cli.threads, 4)}"
        )
        print(
            "MFEprimer threads : not user-configurable in the supported "
            "MFEprimer 3.1 full-QC command"
        )

        if parameters is None:
            print("MFEprimer search  : defaults (0-2000 bp; Tm >=30 °C)")
        elif automatic_tm_size:
            # The scalar tm_cutoff/min_size/max_size entries are only a
            # summary for compatibility. The actual full-QC command receives
            # values from the per-assay mappings in reporting.py.
            cutoffs = parameters["tm_cutoff_by_scheme"]
            search_min = parameters["min_size_by_scheme"]
            search_max = parameters["max_size_by_scheme"]
            if not all(
                isinstance(mapping, dict)
                and all(scheme in mapping for scheme in selected_schemes)
                for mapping in (cutoffs, search_min, search_max)
            ):
                raise ValueError("Incomplete per-assay varVAMP search parameters.")
            values = [float(cutoffs[scheme]) for scheme in selected_schemes]
            print("MFEprimer search  : AUTOMATIC varVAMP, per primer pair")
            print(
                f"Per-pair Tm -t    : {min(values):.2f}-{max(values):.2f} °C "
                f"(margin -{parameters['tm_margin']} °C)"
            )
            print(
                "Per-pair size     : separate broad -s/-S for each assay "
                "(see table above)"
            )
            print(
                f"Size tolerance   : ±{parameters['size_margin_percent']}% "
                "of each varVAMP expected size; report annotation only"
            )
        elif parameters.get("mode") == "varvamp_tm_per_assay":
            print(
                "MFEprimer search  : per-assay varVAMP primer Tm "
                f"(margin {parameters['tm_margin']} °C); "
                f"{parameters['min_size']}-{parameters['max_size']} bp"
            )
            print("Tm thresholds     : individual per selected assay (table above)")
        else:
            print(
                "MFEprimer search  : custom; "
                f"{parameters['min_size']}-{parameters['max_size']} bp; "
                f"Tm >={parameters['tm_cutoff']} °C"
            )

        if automatic_tm_size:
            print("Global size filter: none (per-assay margins already selected)")
        elif min_target_size is None:
            print("Post-search size  : none")
        else:
            print(f"Post-search size  : {min_target_size}-{max_target_size} bp")

        print("Coverage          : unique HitIDs / final retained validation database")
        if assay_mode == "qpcr":
            print("Probe             : optional, after PCR-product filtering")
            print(
                "Secondary QC      : MFEprimer hairpin/dimer sections concern "
                "LEFT/RIGHT primer inputs; probe structure is not tested there"
            )
        else:
            print("Probe             : not applicable")

        if assay_metadata:
            print("Design metadata   : original varVAMP primer Tm retained for each assay")
            print("Expected locus    : role-based TARGET; genomic locus not yet verified")
        tiled_individual_requested = False
        if assay_mode == "tiled":
            tiled_individual_requested = cli.tiled_individual is not False
            print(
                "TILED postprocessing: "
                + ("PCR recovery profiles, compact individual mapping, PDF and report"
                   if tiled_individual_requested else "not requested")
            )
            print("TILED multiplex QC: separate optional analysis")

        if not ask_yes_no("Run validation now?"):
            print("Validation cancelled.")
            return 0

        run_result = run_mfeprimer_pairs(
            schemes,
            selected_schemes,
            assay_inputs_dir,
            mfeprimer_results_dir,
            probe_results_dir,
            summary_results_dir,
            database,
            parameters,
            total_target_sequences,
            min_target_size,
            max_target_size,
            assay_mode,
            cli.threads,
        )

        validation_manifest = results_dir / "validation_manifest.json"
        write_validation_manifest(
            validation_manifest,
            project_name=project_name,
            run_id=run_id,
            design_manifest_path=design_manifest_path,
            design_manifest=design_manifest,
            design_run_id=design_run_id,
            assay_mode=assay_mode,
            varvamp_result_dir=result_dir,
            workdir=workdir,
            results_dir=results_dir,
            source_database=original_database,
            raw_stats=raw_stats,
            length_filter_description=length_filter_description,
            retained_database=filtered_database,
            retained_stats=filtered_stats,
            formatted_database=database,
            index_info=index_info,
            selected_schemes=selected_schemes,
            mfeprimer_parameters=parameters,
            threads=cli.threads,
            run_result=run_result,
        )

        # Extend the existing manifest without changing any keys consumed
        # by reporting.py or other modules. Extra entries are additive.
        manifest_data = json.loads(validation_manifest.read_text(encoding="utf-8"))
        manifest_data.setdefault("result_directories", {}).update({
            "database": portable_project_path(database_results_dir),
        })
        manifest_data.setdefault("validation_database", {})[
            "retained_fasta_permanent"
        ] = portable_project_path(permanent_retained_database)
        manifest_data["assay_sequences_dir"] = portable_project_path(
            permanent_assay_inputs
        )
        manifest_data.setdefault("product_filter", {}).update({
            "min_target_size": min_target_size,
            "max_target_size": max_target_size,
        })

        # These values are reference-design metadata; they do not establish
        # successful locus-specific amplification on every validation genome.
        if assay_metadata:
            manifest_data["varvamp_assay_metadata"] = {
                scheme: assay_metadata[scheme]
                for scheme in selected_schemes
            }
            tm_metadata_tsv = permanent_assay_inputs / "assay_tm_metadata.tsv"
            if tm_metadata_tsv.is_file():
                manifest_data["assay_tm_metadata_tsv"] = portable_project_path(
                    tm_metadata_tsv
                )
            metadata_tsv = permanent_assay_inputs / "assay_metadata.tsv"
            if metadata_tsv.is_file():
                manifest_data["assay_metadata_tsv"] = portable_project_path(
                    metadata_tsv
                )

        tm_parameters_file = run_result.get("mfeprimer_tm_parameters")
        if tm_parameters_file is not None and Path(tm_parameters_file).is_file():
            manifest_data.setdefault("summary_files", {})[
                "mfeprimer_tm_parameters"
            ] = portable_project_path(Path(tm_parameters_file))

        if assay_mode == "tiled":
            # Record the plan BEFORE hashing the source manifest. This is not
            # a completion flag: the separate report proves postprocessing ran.
            manifest_data["tiled_individual_postprocessing"] = {
                "requested": tiled_individual_requested,
                "individual_images_requested": cli.tiled_individual_images,
                "new_alignment_layout": "compact",
                "status": "SEPARATE_POST_VALIDATION_STAGE",
                "report_directory": portable_project_path(
                    results_dir / "tiled_individual_reporting"
                ),
            }

        validation_manifest.write_text(
            json.dumps(manifest_data, indent=2) + "\n", encoding="utf-8"
        )

        print(f"Validation manifest : {compact_path(validation_manifest)}")
        print(f"Permanent results   : {compact_path(results_dir)}")
        print(f"Working files       : {compact_path(workdir)}")
        if assay_mode == "tiled" and tiled_individual_requested:
            return _run_requested_tiled_postprocessing(
                results_dir, individual_images=cli.tiled_individual_images,
            )
        if assay_mode == "tiled":
            print(
                "Individual postprocessing can be started later with "
                "--tiled-postprocess-run and this completed validation directory."
            )
        return 0

    except (
        FileNotFoundError,
        ValueError,
        RuntimeError,
        KeyboardInterrupt,
    ) as error:
        log_line("ERROR: " + str(error))
        print(f"\nERROR: {error}", file=sys.stderr)
        return 1
