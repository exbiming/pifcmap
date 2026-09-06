# Reference Bundles

pIFCmap keeps software code and reference bundles separate so that both versions are explicit.

Reference bundles are downloaded from the dedicated GitHub Release `reference-assets`, not from software version tags such as `v1.2.2`. This keeps software versions and reference data versions independent.

## Current Reference

The current default reference uses:

- preset name: `plant17_v2026.04.23`
- asset: `pifcmap-reference-plant17-v2026.04.23.tar.gz`
- checksum file: `pifcmap-reference-plant17-v2026.04.23.tar.gz.sha256`
- asset release: `reference-assets`

This reference contains the frozen 17-species Plant IDR grammar atlas used by the stage09-backed predictor.

## Install

```bash
pifcmap ref install plant17_v2026.04.23
```

The same installation is triggered automatically when you run prediction without an installed default reference:

```bash
pifcmap -i proteins.fa -o output_path
```

While the repository is private, `gh` must be installed, authenticated, and authorized for `exbiming/pifcmap`.

`ref install` downloads into a staging directory, verifies the archive checksum and extracted reference, and only then replaces an existing preset. A failed forced reinstall preserves the previous reference. Successful installs include a local receipt containing the released archive SHA256. The success message includes the installed path, manifest species count, and calibration file count.

By default, the reference is installed under:

```text
~/.pifcmap/references/plant17_v2026.04.23
```

To keep the reference inside a project folder, set a project-local registry root before installing or predicting:

```bash
export PIFCMAP_REFERENCE_ROOT=./pifcmap_references
pifcmap ref install plant17_v2026.04.23
```

## List

```bash
pifcmap ref list
```

## Check

```bash
pifcmap ref check plant17_v2026.04.23
```

`ref check` validates required files, manifest columns, calibration files, and paths recorded in the reference manifest.

This is optional after `ref install`, because installation already runs the same strict reference validation before reporting success.

You can also check an unregistered reference directory directly:

```bash
pifcmap ref check references/pifcmap-reference-plant17-v2026.04.23
```

## Use A Custom Reference

Every command that accepts `-r/--reference` can use either a preset name or a directory path:

```bash
pifcmap -i my_idrs.fa -o output_path -m idr -r plant17_v2026.04.23
pifcmap -i my_idrs.fa -o output_path -m idr -r references/pifcmap-reference-plant17-v2026.04.23
```

Use manual registration only for custom or offline reference directories:

```bash
pifcmap ref register plant17_v2026.04.23 references/pifcmap-reference-plant17-v2026.04.23
```
