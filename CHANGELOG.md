# Changelog

## 0.1.1 - 2026-05-05

- Treat GitHub `main` as the current private pre-release source.
- Simplified prediction entrypoint to `pifcmap -i ...`; the old `pifcmap predict ...` subcommand is intentionally removed.
- Added Plant17 selected-species aliases and documentation for pIFCmap labels, scientific names, and UniProt official abbreviations.
- Rejected empty selected-species lists before invoking the backend.
- Added mutation mode via `pifcmap -im ... -k ...`, using Colab-derived conservative IDR grammar mutations and before/after pIFCmap scoring.

## 0.1.0 - 2026-04-24

- Initial private pre-release skeleton.
- Added the original `pifcmap predict` prototype, later superseded on `main` by direct `pifcmap -i ...` usage.
- Added `pifcmap ref list`, `pifcmap ref check`, and `pifcmap ref register`.
- Added stage09 backend packaging and pIFC acceptance threshold override.
- Added basic installation, CLI, reference, and output documentation.
- Improved pre-release user documentation and CLI help for installation, reference setup, prediction modes, outputs, and troubleshooting.
