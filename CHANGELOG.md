# Changelog

All notable changes to the PCR Assay Design and In Silico Validation
Workflow are documented in this file.

The project follows a release-based changelog structure inspired by
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

Changes under `Unreleased` correspond to ongoing development and may
be modified before the next stable release.

---

## [Unreleased]

### Added

#### Project architecture

- Introduced a modular Python package architecture.
- Added separate packages for assay design and validation.
- Added dedicated Python package entry points.
- Introduced separate modules for workflow orchestration, reporting,
  file management, and user interaction.
- Added run-specific directory management.

#### Reporting and result organization

- Added structured reporting for SINGLE, QPCR, and TILED modes.
- Added mode-specific result summaries.
- Added separate reporting of predicted products and unique HitIDs.
- Added expected and observed product-size comparison reports.
- Added structured secondary-structure quality-control reports.
- Added machine-readable TSV and JSON reporting artifacts.
- Added reporting of retained and excluded records.
- Added additional result metadata for scientific interpretation.

#### QPCR reporting

- Added dedicated probe evaluation summaries.
- Added product-level and HitID-level reporting.
- Added human-readable alignment reports.
- Added probe variant statistics.
- Added mismatch-position reporting.
- Added explicit reporting of conditional and global percentages.
- Added clearer distinctions between unavailable observations
  and measured zero values.

#### TILED reporting

- Added individual sequence-level reporting.
- Added assay recovery profile summaries.
- Added per-record summary tables.
- Added individual alignment and visualization artifacts.
- Added consolidated PDF visualization reports.
- Added visualization indexes and reporting metadata.
- Added explicit documentation of interpretation limitations.

#### Reproducibility and provenance

- Added structured design and validation manifests.
- Added parent design-run identification.
- Added dataset integrity checksums.
- Added recording of selected assays.
- Added validation database provenance records.
- Added retention of input metadata.
- Added software-version reporting.
- Added project-relative path management.
- Added separate storage for temporary and permanent artifacts.

#### Example datasets and reports

- Added selected example input datasets.
- Added example design reports for the three supported modes.
- Added example validation reports for SINGLE, QPCR, and TILED.
- Added selected example visualizations.
- Added repository-specific exceptions for example datasets
  and selected result files.

### Changed

#### Software organization

- Reorganized the historical standalone scripts into Python packages.
- Separated scientific processing from reporting responsibilities.
- Reorganized validation modules by functional responsibility.
- Improved consistency between module interfaces.

#### Terminal interface

- Harmonized section titles and terminal formatting.
- Improved readability of comparison tables.
- Reduced redundant terminal messages.
- Clarified the distinction between available and selected assays.
- Added more consistent presentation of input identifiers and records.
- Improved mode-specific terminal messages.
- Reserved extended technical information for verbose output
  where applicable.

#### Result interpretation

- Clarified the distinction between predicted products and unique
  sequence identifiers.
- Clarified dataset denominators used in reported percentages.
- Distinguished retained products from product classifications.
- Improved terminology for optional evaluation stages.
- Improved reporting of unavailable and skipped results.
- Clarified the distinction between assay recovery and
  sequence-level positional coverage.

#### File organization

- Reorganized validation outputs into dedicated directories.
- Separated database records, assay inputs, coverage reports,
  quality-control reports, and mode-specific outputs.
- Improved consistency of result filenames.
- Separated reconstructible working files from permanent results.
- Updated Git ignore rules for selected example artifacts.

### Fixed

- Corrected mode-independent terminal messages that referenced
  qPCR probes during SINGLE and TILED reporting.
- Corrected ambiguous terminology in retained-product reporting.
- Removed redundant display of assay information.
- Improved consistency between terminal summaries and saved reports.
- Corrected premature success messages during database index checks.
- Clarified the interpretation of sequence-length filtering.
- Improved reporting of duplicate FASTA identifiers.
- Improved handling of missing or unavailable reporting artifacts.

### Documentation

The following documentation updates are being prepared as part
of the current development cycle:

- Updated main project documentation.
- Updated repository structure descriptions.
- Updated input dataset documentation.
- Expanded result interpretation guidelines.
- Expanded reproducibility and provenance documentation.
- Updated contribution guidelines.
- Reviewed software citation metadata.
- Reviewed software licensing information.
- Reviewed environment specification documentation.

### Known limitations

- Docker configuration requires reconciliation with the modular
  Python package architecture.
- Complete container compatibility has not yet been independently
  verified for the current development revision.
- Complete cross-platform compatibility has not been established.
- Dependency resolution requires independent verification.
- Comprehensive automated regression testing remains incomplete.
- Historical manifests may differ from current output schemas.
- Scientific performance requires independent evaluation.
- Computational predictions do not establish experimental or
  diagnostic performance.

### Pending before stable release

- Complete software integration testing.
- Complete documentation review.
- Reconcile release and citation metadata.
- Review dependency compatibility.
- Review output-file consistency.
- Verify reproducibility across independent environments.
- Complete independent scientific review.
- Assign the next stable release version.

---

## [1.3.0] - 2026-09-07

### Added

- Added Docker environment support for the historical workflow.
- Added `Dockerfile`.
- Added `compose.yaml` with dedicated design and validation services.
- Added `.dockerignore`.
- Added automatic installation of MARS during Docker image construction.
- Added automatic installation of MFEprimer 3.1.0 during Docker
  image construction.
- Added container-based execution support for the design workflow.
- Added container-based execution support for the validation workflow.

### Changed

- Introduced improvements to environment portability.
- Introduced portable manifest management.

### Compatibility note

This release corresponds to the historical standalone-script
architecture.

Subsequent development introduced a modular Python package structure.
Container compatibility must therefore be evaluated separately for
the current development branch.

---

## Release policy

The project uses the following versioning conventions:

| Release type | Description |
|---|---|
| Major | Changes introducing significant compatibility breaks |
| Minor | New functionality and backward-compatible improvements |
| Patch | Bug fixes and maintenance updates |
| Unreleased | Changes currently under development |

Development versions should not be interpreted as independently
validated stable releases.

Each stable release should include:

- A version identifier.
- A release date.
- Updated documentation.
- Updated citation metadata.
- A summary of notable changes.
- Documented compatibility requirements.
- Documented known limitations.

---

## Related documentation

| Document | Description |
|---|---|
| [README.md](README.md) | Main project documentation |
| [data/README.md](data/README.md) | Input dataset documentation |
| [CONTRIBUTING.md](CONTRIBUTING.md) | Contribution guidelines |
| [CITATION.cff](CITATION.cff) | Software citation metadata |
| [environment.yml](environment.yml) | Environment specification |
| [LICENSE](LICENSE) | Software license |

---

## Project repository

- [GitHub repository](https://github.com/Epigenome-Sb/PCR-assay-design-workflow)
- [Development branch](https://github.com/Epigenome-Sb/PCR-assay-design-workflow/tree/development)
- [Issues](https://github.com/Epigenome-Sb/PCR-assay-design-workflow/issues)
- [Releases](https://github.com/Epigenome-Sb/PCR-assay-design-workflow/releases)