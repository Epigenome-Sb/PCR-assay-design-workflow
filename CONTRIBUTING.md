# Contributing to PCR Assay Design and In Silico Validation Workflow

Thank you for your interest in contributing to this project.

Contributions from researchers, bioinformaticians, software developers,
and documentation contributors are welcome.

The project aims to promote scientific transparency, reproducibility,
maintainability, and accessibility in computational biology.

Contributions can be submitted through GitHub Issues and Pull Requests.

---

## Table of contents

- [Project overview](#project-overview)
- [Types of contributions](#types-of-contributions)
- [Repository structure](#repository-structure)
- [Branching strategy](#branching-strategy)
- [Reporting a problem](#reporting-a-problem)
- [Requesting a feature](#requesting-a-feature)
- [Development guidelines](#development-guidelines)
- [Scientific integrity](#scientific-integrity)
- [Testing and quality assurance](#testing-and-quality-assurance)
- [Documentation](#documentation)
- [Reproducibility](#reproducibility)
- [Data confidentiality](#data-confidentiality)
- [Pull request guidelines](#pull-request-guidelines)
- [Commit messages](#commit-messages)
- [Security issues](#security-issues)
- [Code of conduct](#code-of-conduct)
- [License](#license)
- [Contact](#contact)

---

## Project overview

The repository is organized around two complementary Python packages.

| Package | Responsibility |
|---|---|
| `pcr_workflow/design/` | Assay-design workflow |
| `pcr_workflow/validation/` | In silico validation workflow |

The project supports three VarVAMP assay modes:

- `SINGLE`
- `QPCR`
- `TILED`

Each workflow has its own Python entry point, modules, execution
management, and reporting components.

For a general description of the project, see the
[main README](README.md).

---

## Types of contributions

The following contributions are welcome:

- Bug reports.
- Software maintenance.
- Documentation improvements.
- Code readability improvements.
- Unit and integration tests.
- Error handling improvements.
- Reproducibility improvements.
- Accessibility improvements.
- Scientific documentation.
- Report and visualization improvements.
- Dependency compatibility reports.
- Cross-platform compatibility reports.
- Scientific references and citation corrections.

Substantial architectural or scientific changes should be discussed
through a GitHub Issue before submitting a Pull Request.

---

## Repository structure

The main repository structure is organized as follows:

```text
PCR-assay-design-workflow/
├── pcr_workflow/
│   ├── __init__.py
│   ├── design/
│   │   ├── __init__.py
│   │   ├── __main__.py
│   │   └── workflow.py
│   └── validation/
│       ├── __init__.py
│       ├── __main__.py
│       └── workflow.py
├── data/
│   ├── README.md
│   ├── design/
│   └── validation/
├── results/
├── work/
├── environment.yml
├── Dockerfile
├── compose.yaml
├── README.md
├── CHANGELOG.md
├── CITATION.cff
├── CONTRIBUTING.md
└── LICENSE
```

This is an abbreviated representation. Additional modules are present
within each Python package.

Contributors should preserve the existing modular architecture and
separation of responsibilities.

---

## Branching strategy

The recommended branching strategy is:

| Branch | Purpose |
|---|---|
| `main` | Stable releases |
| `development` | Integration of ongoing development |
| `version-originale` | Historical implementation |
| `feature/*` | New features |
| `fix/*` | Bug fixes |
| `docs/*` | Documentation changes |
| `test/*` | Testing improvements |
| `refactor/*` | Code restructuring |

New contributions should generally target the `development` branch.

The `main` branch should be reserved for reviewed and approved releases.

The `version-originale` branch should remain available for historical
reference.

### Creating a contribution branch

```bash
git switch development
git pull --ff-only origin development
git switch -c feature/short-description
```

Use a descriptive branch name that reflects the contribution.

Examples:

```text
docs/update-readme
fix/report-formatting
test/manifest-serialization
refactor/path-management
feature/html-reporting
```

---

## Reporting a problem

Before creating a new issue, please check whether the problem has
already been reported.

When reporting a bug, provide sufficient information to reproduce and
understand the issue.

### Required information

- Operating system and version.
- Hardware architecture.
- Python version.
- Installation method.
- Software version or Git commit.
- Workflow concerned.
- Assay mode, when applicable.
- Expected behavior.
- Observed behavior.
- Complete error message.
- Relevant software versions.
- Minimal non-confidential example, when appropriate.

Remove confidential information before publishing commands, logs,
screenshots, or example files.

### Environment information

The following commands can help document the software environment:

```bash
python --version
git --version
git branch --show-current
git rev-parse HEAD
```

For Conda environments:

```bash
conda --version
conda list
```

For Docker-related issues:

```bash
docker --version
docker compose version
docker compose config --quiet
```

Review all outputs before sharing them publicly.

### Bug report template

```text
Title:
Short description of the problem.

Environment:
- Operating system:
- Architecture:
- Python version:
- Installation method:
- Git commit:
- Workflow:
- Assay mode:

Description:
Describe the problem.

Steps to reproduce:
Provide a minimal description of the issue.

Expected behavior:
Describe the expected result.

Observed behavior:
Describe the actual result.

Error message:
Include the relevant error message.

Additional information:
Provide sanitized logs, screenshots, or supporting information.
```

---

## Requesting a feature

Feature requests should describe the problem, motivation, and expected
benefits of the proposed change.

Please include:

- A clear description of the requested feature.
- The scientific or technical motivation.
- The affected workflow or module.
- Expected user benefits.
- Potential compatibility implications.
- Relevant scientific references, when applicable.
- Potential limitations or risks.

### Feature request template

```text
Title:

Current limitation:

Proposed feature:

Scientific or technical motivation:

Expected benefit:

Affected modules:

Compatibility considerations:

Relevant references:

Additional information:
```

---

## Development guidelines

### Python code

Contributors should:

- Follow PEP 8 conventions.
- Use clear and descriptive variable names.
- Use type annotations where appropriate.
- Write meaningful docstrings.
- Prefer small functions with clearly defined responsibilities.
- Avoid unnecessary duplication.
- Avoid unnecessary dependencies.
- Preserve existing public interfaces whenever possible.
- Provide informative and actionable error messages.
- Avoid silent failures.

### Code organization

The project follows a modular architecture.

Contributors should maintain a clear separation between:

- Workflow orchestration.
- User interaction.
- File management.
- Data representation.
- Scientific processing.
- Reporting.
- Visualization.
- Execution logging.

Avoid introducing unrelated responsibilities into the same module.

### File and path management

- Prefer `pathlib.Path` for filesystem operations.
- Avoid hard-coded machine-specific paths.
- Preserve cross-platform compatibility where possible.
- Use UTF-8 encoding for text files.
- Keep temporary files separate from permanent results.
- Avoid overwriting existing scientific results unintentionally.

### Error handling

- Raise explicit exceptions for invalid inputs.
- Avoid suppressing unexpected exceptions.
- Preserve relevant diagnostic information.
- Clearly distinguish warnings from errors.
- Avoid reporting successful completion when an operation has failed.
- Document known limitations.

---

## Scientific integrity

Scientific transparency is a fundamental principle of this project.

Contributions affecting scientific interpretation must be clearly
documented and reviewed.

Authors of such contributions should:

- Explain the scientific rationale.
- Provide appropriate references.
- Describe assumptions and limitations.
- Document changes affecting reported results.
- Distinguish computational predictions from experimental evidence.
- Clearly identify the unit of observation for each reported metric.
- Document denominators used in percentages.
- Avoid unsupported claims of biological or diagnostic performance.

Changes affecting scientific interpretation should undergo appropriate
independent review before inclusion in a stable release.

### Scientific terminology

Use consistent terminology throughout the project.

Distinguish clearly between:

- Input records and retained records.
- Individual observations and aggregate statistics.
- Predicted products and unique sequence identifiers.
- Missing results and measured zero values.
- Computational predictions and experimental observations.
- Technical quality control and scientific validation.

Avoid introducing ambiguous terminology into reports, documentation,
or terminal messages.

---

## Testing and quality assurance

Contributions should include appropriate tests whenever possible.

### Recommended testing categories

| Test category | Purpose |
|---|---|
| Unit tests | Verify individual software components |
| Integration tests | Verify interactions between modules |
| Regression tests | Detect unintended behavioral changes |
| File-format tests | Verify expected output structure |
| Serialization tests | Verify JSON and TSV consistency |
| Compatibility tests | Verify supported environments |
| Error-handling tests | Verify behavior under invalid conditions |
| Documentation tests | Verify examples and internal links |

Use synthetic, non-sensitive test fixtures wherever possible.

### Python syntax verification

The Python source tree can be checked for syntax errors using:

```bash
python -m compileall pcr_workflow
```

Successful compilation confirms Python syntax validity only.

Additional testing is required to establish functional correctness,
dependency compatibility, reproducibility, and scientific validity.

### Regression testing

Contributors should verify that changes do not unintentionally alter:

- Existing output schemas.
- Public function interfaces.
- File naming conventions.
- Directory organization.
- Manifest structure.
- Existing reporting behavior.
- Error and warning semantics.

Any intentional change should be documented in the Pull Request.

---

## Documentation

Documentation should be written in clear scientific English.

Update the relevant documentation whenever a contribution changes
software behavior, output structure, compatibility, or interpretation.

| File | Purpose |
|---|---|
| `README.md` | Main project documentation |
| `data/README.md` | Dataset documentation |
| `CHANGELOG.md` | Release and modification history |
| `CITATION.cff` | Software citation metadata |
| `CONTRIBUTING.md` | Contribution guidelines |
| `LICENSE` | Software licensing terms |
| `environment.yml` | Environment specification |

Documentation should:

- Use consistent terminology.
- Explain abbreviations.
- Define reported statistics.
- Describe measurement units.
- Document assumptions and limitations.
- Use relative repository links whenever possible.
- Avoid unsupported scientific claims.

Scientific references should include persistent identifiers such as
DOIs whenever available.

---

## Reproducibility

Contributors should preserve the project's provenance and
reproducibility mechanisms.

Relevant information includes:

- Software version.
- Git commit identifier.
- Dependency versions.
- Input file identities.
- Dataset checksums.
- Execution settings.
- Workflow identifiers.
- Parent project relationships.
- Output file inventories.
- Execution logs.

Changes affecting provenance records must be documented.

Existing results and historical manifests should remain interpretable
whenever reasonably possible.

If backward compatibility cannot be maintained, describe the
incompatibility and provide migration documentation where appropriate.

---

## Data confidentiality

Contributors are responsible for ensuring that submitted data can
legally and ethically be shared.

Do not submit:

- Confidential biological datasets.
- Restricted-access sequence collections.
- Unpublished data without authorization.
- Patient identifiers.
- Personally identifiable information.
- Private credentials.
- API keys.
- Authentication tokens.
- Private database access information.
- Machine-specific information containing sensitive details.

Avoid committing large generated files unless they are explicitly
approved as public repository examples.

The repository's `.gitignore` file defines default exclusions.
However, contributors must review staged files before committing.

See [data/README.md](data/README.md) for additional information.

---

## Pull request guidelines

Each Pull Request should address a clearly defined objective.

### Before submitting

- Synchronize with the target branch.
- Review all modified files.
- Remove unnecessary temporary files.
- Verify documentation consistency.
- Check for unintended changes.
- Perform appropriate tests.
- Update the changelog when relevant.
- Confirm that no confidential information is included.
- Describe any known limitations.

### Pull request template

```markdown
## Summary

Describe the proposed changes.

## Motivation

Explain why the changes are needed.

## Type of change

- [ ] Bug fix
- [ ] New feature
- [ ] Documentation
- [ ] Refactoring
- [ ] Testing
- [ ] Compatibility
- [ ] Other

## Affected components

List the affected modules and files.

## Testing

Describe the tests performed and their results.

## Scientific impact

Describe any changes affecting scientific interpretation.
Use "None" when applicable.

## Backward compatibility

Describe any compatibility implications.

## Documentation

- [ ] README updated, if applicable
- [ ] Changelog updated, if applicable
- [ ] Relevant documentation updated

## Additional information

Include any relevant limitations or supporting information.
```

---

## Commit messages

Use clear, concise and descriptive commit messages.

The following format is recommended:

```text
<type>: <short description>
```

Examples:

```text
docs: update project documentation
fix: correct terminal table formatting
test: add manifest serialization tests
refactor: simplify path management
feat: add downloadable HTML reports
chore: update dependency metadata
```

Recommended commit types:

| Type | Purpose |
|---|---|
| `feat` | New feature |
| `fix` | Bug fix |
| `docs` | Documentation |
| `test` | Test addition or modification |
| `refactor` | Code restructuring |
| `chore` | Maintenance |
| `perf` | Performance improvements |
| `ci` | Continuous integration |
| `build` | Build system changes |
| `revert` | Reversion of a previous change |

---

## Security issues

Please do not disclose unresolved security vulnerabilities through
public GitHub Issues.

Report security concerns privately to the repository maintainers
through an available private communication channel.

Do not include sensitive credentials or confidential datasets in
security reports.

---

## Code of conduct

All contributors are expected to:

- Communicate respectfully and professionally.
- Respect different scientific perspectives.
- Provide constructive feedback.
- Acknowledge the contributions of others.
- Respect data privacy and confidentiality.
- Maintain scientific integrity.
- Avoid harassment and discriminatory behavior.

Scientific disagreements should be addressed through evidence,
transparent reasoning, and respectful discussion.

---

## License

This project is distributed under the GNU General Public License
version 3 or later.

Unless explicitly stated otherwise, contributions are expected to
be compatible with the project's licensing terms.

See [LICENSE](LICENSE) for additional information.

---

## Contact

For general questions, bug reports, documentation corrections,
and feature requests, please use the repository's GitHub Issues page.

- Project: [PCR Assay Design and In Silico Validation Workflow](https://github.com/Epigenome-Sb/PCR-assay-design-workflow)
- Issues: [GitHub Issues](https://github.com/Epigenome-Sb/PCR-assay-design-workflow/issues)

Thank you for contributing to this project.