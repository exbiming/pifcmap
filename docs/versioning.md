# Versioning

pIFCmap uses `x.y.z` software versions.

- `x` starts at `1` and changes for major architecture changes.
- `y` changes for user-visible feature additions that keep the current architecture.
- `z` changes for bug fixes, packaging fixes, documentation fixes, and release-mechanism fixes.

Git tags use a leading `v`, for example `v1.2.2`. Python package metadata and runtime output use the bare version, for example `1.2.2`.

## Reference Versions

Software versions and reference bundle versions are separate.

- Software version example: `1.2.2`.
- Reference preset example: `plant17_v2026.04.23`.
- Reference asset release: `reference-assets`.

The `reference-assets` GitHub Release is the stable download location for reference bundles. New reference bundles can be added there without changing old bundle filenames. Old reference assets should remain available so previous analyses can be reproduced.

When a future software release changes the default reference, update the default reference preset and archive names in the code, but keep the download release independent from the software version.

## Release Checklist

For each software release, update:

- `pyproject.toml`
- `src/pifcmap/version.py`
- `conda-recipe/meta.yaml`
- `CITATION.cff`
- `CHANGELOG.md`

Then run the test suite, tag the release as `vX.Y.Z`, and create the matching GitHub software Release.

Release wheels that bundle the current MobiDB-lite executables must carry a Linux x86-64 platform tag; they must not be published as `py3-none-any` or as a conda `noarch` package.
