# PCR Assay Design and In Silico Validation Workflow

[![License: GPL v3+](https://img.shields.io/badge/License-GPLv3%2B-blue.svg)](LICENSE)
[![Python 3.11](https://img.shields.io/badge/Python-3.11-blue.svg)](environment.yml)

This Python project links a PCR assay design to one or more *in silico* evaluations. It records which sequences, assays and software versions contributed to each report. Researchers can use the reports to compare predictions across a collection and trace a summary value back to individual records.

**Choose the question you want to answer.**

| Mode | Question | First report to read |
|---|---|---|
| [SINGLE](#single) | How many distinct records have a retained prediction for each assay? | `coverage/coverage_results.tsv` |
| [QPCR](#qpcr) | Was the probe assessed, and which records contribute to the joint percentage? | `validation_manifest.json`, then `coverage/coverage_results.tsv` |
| [TILED](#tiled) | Which selected assays are represented for each record, and what intervals are reported? | `tiled_individual_reporting/genome_summary.tsv`, when available |

> **Scientific scope**
> The reports describe predictions on the supplied records. Experimental performance, diagnostic accuracy and multiplex compatibility require separate evidence.

[Examples](#examples) · [Project layout](#project-layout) · [Environment](#environment-and-compatibility) · [Design records](#design-records) · [Validation records](#validation-records) · [Column guide](#column-guide) · [Troubleshooting](#troubleshooting) · [Reproducibility](#reproducibility-and-provenance) · [Limitations](#scientific-interpretation-and-limitations) · [Citation](#citation)

## Examples

These three archived runs illustrate the reporting formats at [revision 0b5dfa6](https://github.com/Epigenome-Sb/PCR-assay-design-workflow/commit/0b5dfa600014227a99b0d2bb7118484ed8e79e10). They are examples of file organization. Their presence alone does not establish scientific validity.

| Mode | Validation run | Run metadata | Summary table |
|---|---|---|---|
| SINGLE | `20261220_194211` | [Manifest](results/329852/validation/20261220_194211/validation_manifest.json) | [Coverage TSV](results/329852/validation/20261220_194211/coverage/coverage_results.tsv) |
| QPCR | `20261220_193716` | [Manifest](results/329852/validation/20261220_193716/validation_manifest.json) | [Coverage TSV](results/329852/validation/20261220_193716/coverage/coverage_results.tsv) |
| TILED | `20261220_192934` | [Manifest](results/329852/validation/20261220_192934/validation_manifest.json) | [Coverage TSV](results/329852/validation/20261220_192934/coverage/coverage_results.tsv) |

## Reading an existing run

Open `validation_manifest.json` first. Record the project, validation run ID and parent design ID. Compare the selected assays, filter and denominator before interpreting a difference between two tables. A folder modification time can change when files are copied.

All paths in the following table are relative to the validation run directory.

| Question | File relative to the validation run |
|---|---|
| Which assays were available? | `inputs/assay_manifest.tsv` |
| Which assays were selected? | `validation_manifest.json` |
| How many records were retained? | `database/validation_database.tsv` |
| Where is the cross-assay comparison? | `coverage/coverage_results.tsv` |
| Where are expected and observed sizes compared? | `coverage/expected_size_summary.tsv` |
| Where are primer QC summaries? | `mfeprimer/quality_control/secondary_structure_summary.tsv` |
| Where are the original run messages? | `validation.log`, if retained locally |

A repository snapshot can contain a subset of a local run. A missing file in Git does not, by itself, establish that the corresponding stage failed. Check the run manifest and log.

## Project layout

```text
PCR-assay-design-workflow/
├── pcr_workflow/
│   ├── design/
│   │   ├── __main__.py
│   │   └── workflow.py
│   └── validation/
│       ├── __main__.py
│       ├── workflow.py
│       └── reporting.py
├── data/
│   ├── design/
│   └── validation/
├── results/
├── work/
├── environment.yml
├── Dockerfile
└── compose.yaml
```

This abbreviated tree shows the Python packages and the main storage locations. The two entry points are `pcr_workflow.design` and `pcr_workflow.validation`. Each package delegates to its own `workflow.main()`.

The storage areas have distinct purposes:

| Directory | Role |
|---|---|
| `data/` | User-provided biological input datasets |
| `work/` | Reconstructible intermediate and technical files |
| `results/` | Scientific outputs, summaries, logs, and provenance records |

Each execution receives an isolated `run_id`, normally a timestamp such as `20260909_011500`.

```text
work/<project>/design/<run_id>/
results/<project>/design/<run_id>/

work/<project>/validation/<run_id>/
results/<project>/validation/<run_id>/
```

---

## Environment and compatibility

The repository contains two Python packages. The [design entry point](pcr_workflow/design/__main__.py) and [validation entry point](pcr_workflow/validation/__main__.py) delegate to the corresponding workflow modules. Older documentation may refer to these stages as Workflow 01 and Workflow 02.

| Component | What the repository specifies |
|---|---|
| Python | [environment.yml](environment.yml) pins Python 3.11.11. |
| Scientific and reporting libraries | The environment file lists Conda and pip dependencies. The run metadata records versions available at execution time. |
| External software | MARS and MFEprimer are mentioned in the project documentation but are absent from the Conda dependency list. |
| Containers | The [Dockerfile](Dockerfile) and [Compose configuration](compose.yaml) use the current `pcr_workflow` package entry points. Static Docker and Compose configuration checks pass; a complete image build and workflow run still need to be exercised. |

The environment file describes intended dependencies. It is insufficient on its own to reconstruct the exact environment of a historical run.

### Containers

Docker Compose runs the modular entry points from the repository root:

```bash
docker compose run --rm design
docker compose run --rm validation
```

The `data/` mount is read-only. Intermediate files and results persist in the host `work/` and `results/` directories. Place input FASTA files and design manifests below `data/` or `results/` respectively; arbitrary host paths outside these mounts are not visible inside the container. Custom `--workdir` and `--results` paths must point inside `/app/work` and `/app/results` to remain writable and persistent. The image targets `linux/amd64`; its configured non-root UID/GID must not already be allocated in the base image and must be able to write to the host output directories. Compose uses `HOST_UID` and `HOST_GID` when set, otherwise both default to `1000`.

### MFEprimer compatibility

The validation module currently depends on the structure of the **MFEprimer 3.x text report**. Recognition of newer index formats does not imply full MFEprimer 4.x report compatibility.

## Inputs and identifiers

| Item | Meaning |
|---|---|
| Design collection | Source records associated with the parent design. |
| Validation collection | Records considered for the evaluation. Their relationship to the design collection matters when interpreting the results. |
| Retained collection | Records remaining after the recorded exclusions. This collection defines the global denominator. |
| `scheme` | Assay identifier within a design. The same name can occur in unrelated designs. |
| `HitID` | First whitespace-delimited token of the FASTA header. It must be unique within the validation collection. |
| `run_id` | Identifier of one execution within a project and stage. |

Two FASTA records can have distinct identifiers and identical sequences. Unique HitIDs therefore count records and do not establish biological independence. Preserve identifiers as text when importing TSV files into a spreadsheet.

## Design records

The design run lives under `results/<project>/design/<run_id>/`.

| Record | Purpose |
|---|---|
| `assay_design_manifest.json` | Run identity, inputs, settings and links to design outputs |
| `workflow_summary.txt` | Human-readable overview, including the downstream alignment |
| `output_inventory.tsv` | Inventory of generated artifacts, when available |
| `alignment/` | Alignment files, quality checks and conservation summaries |
| `varvamp/` | Mode-specific design outputs |
| `workflow.log` | Execution trace, if retained locally |

For reporting, identify the alignment actually used downstream from the run records. An initial alignment, a trimmed alignment and a cleaned design alignment can have different coordinate systems. Identify the exact file whenever citing a position.

## Validation records

The validation run lives under `results/<project>/validation/<run_id>/`. The design and validation run IDs can differ. The copy in `inputs/assay_design_manifest.json` records the parent design.

### Shared results

- `database/validation_database.tsv` describes the source and retained collection. Local runs store a retained copy under `database/retained/` or `database/filtered/`. Temporary indexes belong to `work/`.
- `mfeprimer/mfeprimer_runs.tsv` records assay runs. Per-assay tables under `mfeprimer/<scheme>/` distinguish all, TARGET-only and retained products. A positive-ID list contains identifiers, not a product count.
- `coverage/<scheme>/coverage_summary.txt` provides assay-level details. The size comparison has a separate table, `coverage/<scheme>/expected_size_products.tsv`.
- `mfeprimer/quality_control/` contains the summary and detail tables for primer secondary structures. These tables do not describe probe quality.

### How to read the counts

MFEprimer-predicted products are classified as:

| Class | Interpretation |
|---|---|
| `TARGET` | LEFT × RIGHT or RIGHT × LEFT from the selected scheme |
| `SELF_PRIMING` | LEFT × LEFT or RIGHT × RIGHT |
| `CROSS_SCHEME` | Recognized primers belonging to different schemes |
| `OTHER` | Product that cannot be safely assigned to the selected assay |

`TARGET` describes primer roles. It does not confirm the genomic locus or expected product length. Zero cross-scheme products in separate reports cannot establish multiplex compatibility.

A **product** is one reported prediction. A **HitID** is the first token of a FASTA header. Multiple predictions can share one HitID. A count of unique IDs across classes cannot be obtained by adding the class counts when the same identifier occurs in more than one class.

**PCR coverage (%)** = 100 × distinct retained PCR-positive HitIDs for the assay / total retained validation records.

The selected class filter can include TARGET alone or TARGET plus SELF_PRIMING. CROSS_SCHEME and OTHER are excluded. State the filter and denominator alongside any reported percentage. The retained collection may differ from the original input. A length criterion alone does not establish genome completeness.

### Column guide

The following names are taken from the header of `coverage/coverage_results.tsv`. Each row represents one selected assay in one validation run.

| Column | Interpretation |
|---|---|
| `mode`, `scheme` | Assay mode and identifier within the parent design. |
| `potential_amplicons` | Reported product count before downstream exclusions. |
| `target_products` | Products classified as TARGET before downstream exclusions. |
| `self_priming_products` | Products classified as SELF_PRIMING. |
| `valid_target_amplicons` | Legacy name for the retained product count. Depending on the class filter, this can include SELF_PRIMING. |
| `unique_positive_hitids` | Distinct records with at least one retained product. |
| `primer_pair_coverage_percent` | Percentage of retained validation records with at least one retained product. |
| `qpcr_exact_global_percent` | Joint PCR and exact probe-match percentage across the retained validation collection, when assessed. |

**Illustrative example.** Suppose a report contains 66 retained products distributed across 65 distinct HitIDs in a collection of 150 records. One record contributes a second product. The percentage is `100 × 65 / 150 = 43.33%`. Using 66 as the numerator would count that record twice.

The expected-size summary describes product lengths. Identical minimum and maximum values represent a single observed length. A match to the expected size alone cannot establish genomic location.

### SINGLE

The cross-assay table reports each selected pair separately. When several assays are shown, the same HitID may occur in multiple rows. Summing rows does not give the number of distinct records in the collection.

### QPCR

Probe evaluation is optional. Check whether it ran before interpreting probe columns. A skipped assessment or an undefined conditional percentage should be distinguished from a measured zero.

| File under `probe_blast/<scheme>/` | Unit of observation |
|---|---|
| `probe_blast_summary.txt` | Assay summary and denominators |
| `probe_blast_amplicon_summary.tsv` | Retained product |
| `probe_blast_hitid_summary.tsv` | Distinct HitID |
| `probe_blast_alignments_by_amplicon.txt` | Alignment displayed per product |
| `probe_blast_alignments_by_hitid.txt` | Alignment displayed per HitID |
| `probe_variant_statistics.tsv` | Probe variant |
| `probe_variant_hitid_matrix.tsv` | Variant and HitID |

Joint PCR/probe percentages in the final comparison use the entire retained validation collection. A conditional percentage among PCR-positive records has a different denominator. Variant rows can overlap. Probe alignment coordinates refer to the extracted product.

### TILED

Individual reports, when generated, describe each record in its own coordinate system. Read the following files together.

| Directory | Files | Meaning |
|---|---|---|
| `tiled_individual_reporting/` | `recovery_profiles.tsv`, `genome_summary.tsv` | Grouped assay patterns and per-record summaries |
| `tiled_individual_alignment/` | `individual_alignments.tsv`, `individual_mapping.bed` | Individual mapping records and intervals |
| `tiled_individual_visualization/` | `individual_genome_mapping.pdf`, `individual_genome_index.tsv` | Figures and their index |

In a recovery profile, **V** indicates at least one retained TARGET product for the selected assay and **X** indicates none. Read the positions in the reported assay order. Multiple products from one assay still occupy one position. A full profile covers all selected assays. It does not establish that every nucleotide is covered, that the intended locus was confirmed or that a multiplex pool was validated.

Check the postprocessing status in the validation manifest and the individual summaries before interpreting absent outputs. Git snapshots may exclude BED files, logs or individual images.

## Troubleshooting

| Observation | What to check in the report |
|---|---|
| The summary is absent from `summary/`. | The current cross-assay table is under `coverage/`. |
| The number of products exceeds the number of positive records. | Check the unit of each column and whether a HitID occurs more than once. |
| A probe field is blank or marked N/A. | Check the mode, the `probe_validation` entry and whether any products were retained. Preserve missing values during export. |
| A TILED profile contains only V values but the interval report contains gaps. | The profile counts represented assays. The interval report describes positions on one record. |
| A file listed in a manifest is missing from GitHub. | Compare the local run inventory with [.gitignore](.gitignore). A published snapshot may omit logs, FASTA copies, BED files and individual graphics. |
| Two runs share the same assay names but have different results. | Compare parent design identifiers, collection checksums, selected assays, denominators and filter settings before comparing percentages. |

## Reproducibility and provenance

Each run is isolated by project, workflow stage, and `run_id`.

The workflow records provenance through:

```text
assay_design_manifest.json
validation_manifest.json
workflow_summary.txt
workflow.log
validation.log
```

The manifests are designed to preserve information such as:

- source FASTA paths
- sequence counts
- dataset SHA-256 checksums
- preprocessing decisions
- alignment strategy
- conservation thresholds
- VarVAMP mode and parameters
- selected assays
- validation database and filtering
- MFEprimer settings
- PCR coverage denominator
- probe-validation status
- software versions
- parent design run and validation run identifiers

Paths for files located inside the project are stored relative to the repository root whenever possible, which helps when relocating project directories.

For publication-quality analyses, retain the original accession list and document the source database, retrieval date, inclusion/exclusion criteria, lineage/genotype composition, sequence completeness criteria, and all user-selected scientific parameters.

---

## Scientific interpretation and limitations

### In silico coverage is not wet-lab performance

Sequence-level coverage does not directly establish:

- amplification efficiency
- limit of detection
- analytical sensitivity
- analytical specificity
- robustness to reaction conditions
- probe fluorescence performance
- diagnostic sensitivity or specificity

Experimental validation remains required.

### Validation-database composition matters

Coverage estimates are conditional on the sequences included in the validation dataset. Database bias, incomplete lineage representation, duplicated sequences, partial genomes, and temporal sampling can all affect the resulting percentages.

### Coordinate systems and record independence

Sequence coordinates depend on the underlying record, orientation and starting position. Positions from different alignments or circular records may be incomparable. Retain the coordinate source with any figure or table.

Repeated records and overlap between the design and validation collections can influence aggregate percentages. Describe these dependencies when publishing results.

### Probe mismatch counts

A mismatch count is descriptive. Its experimental effect depends on position, neighboring sequence context, probe chemistry, melting temperature, and reaction conditions.

---

## Software used

The workflow integrates established bioinformatics tools:

| Tool | Role |
|---|---|
| [VarVAMP](https://github.com/jonas-fuchs/varVAMP) | Degenerate primer/probe design for variable sequence alignments |
| [MAFFT](https://mafft.cbrc.jp/alignment/software/) | Multiple-sequence alignment and orientation normalization |
| [MARS](https://github.com/lorrainea/MARS) | Circular-sequence start-position normalization |
| [SeqKit](https://github.com/shenwei356/seqkit) | FASTA manipulation and exact deduplication |
| [CD-HIT](https://github.com/weizhongli/cdhit) | Similarity-based nucleotide clustering with CD-HIT-EST |
| [trimAl](https://github.com/inab/trimal) | Multiple-sequence-alignment trimming |
| [MFEprimer](https://github.com/quwubin/MFEprimer-3.0) | Primer quality control and predicted PCR-product analysis |
| [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/) | qPCR probe sequence matching |

Users should cite the original publications for the tools used in a reported analysis.

---

## Selected software references

- Fuchs J, Kleine J, Schemmerer M, et al. **varVAMP: degenerate primer design for tiled full genome sequencing and qPCR.** *Nature Communications*. 2025;16:5067.
- Katoh K, Standley DM. **MAFFT multiple sequence alignment software version 7: improvements in performance and usability.** *Molecular Biology and Evolution*. 2013;30:772–780. doi:10.1093/molbev/mst010.
- Ayad LAK, Pissis SP. **MARS: improving multiple circular sequence alignment using refined sequences.** *BMC Genomics*. 2017;18:86.
- Li W, Godzik A. **Cd-hit: a fast program for clustering and comparing large sets of protein or nucleotide sequences.** *Bioinformatics*. 2006;22:1658–1659. doi:10.1093/bioinformatics/btl158.
- Capella-Gutiérrez S, Silla-Martínez JM, Gabaldón T. **trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses.** *Bioinformatics*. 2009;25:1972–1973. doi:10.1093/bioinformatics/btp348.
- Wang K, Li H, Xu Y, et al. **MFEprimer-3.0: quality control for PCR primers.** *Nucleic Acids Research*. 2019;47:W610–W613. doi:10.1093/nar/gkz351.
- Shen W, Sipos B, Zhao L. **SeqKit2: A Swiss Army Knife for Sequence and Alignment Processing.** *iMeta*. 2024;e191. doi:10.1002/imt2.191.

---

## Citation

The software author listed in [CITATION.cff](CITATION.cff) is **Aymane Faham**.

At the reviewed commit, the citation file lists version `1.2.0` and the [changelog](CHANGELOG.md) includes `1.3.0`. For work based on a development snapshot, record its exact commit alongside the project title, author and repository URL. Confirm the release metadata before citing a numbered release.

Also cite the original publications for the third-party tools used in the reported run.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for the contribution policy. Its legacy script names refer to the two packages shown above. In a report about an output discrepancy, include the revision, mode, affected table, expected meaning and a minimal anonymized example. Remove sensitive identifiers and local paths before posting logs.

## License

The workflow source code is distributed under the [GNU General Public License v3.0 or later](LICENSE), as specified in the project metadata. Input datasets and third-party software may have separate terms.
