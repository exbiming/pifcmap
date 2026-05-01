# Reference Bundles

`pIFCmap` keeps software code and reference bundles separate.

## Register

```bash
pifcmap ref register plant17_v2026.04.23 references/pifcmap-reference-plant17-v2026.04.23
```

This creates a local preset under `~/.pifcmap/references` by symlink. Use `--copy` to copy the bundle instead.

## List

```bash
pifcmap ref list
```

## Check

```bash
pifcmap ref check plant17_v2026.04.23
```

The check validates required reference files, manifest columns, calibration files, and external paths recorded by the manifest.

## Current Release Asset

The private `v0.1.0` GitHub Release includes the portable self-contained bundle:

- `pifcmap-reference-plant17-v2026.04.23.tar.gz`
- `pifcmap-reference-plant17-v2026.04.23.tar.gz.sha256`

The portable bundle has relative manifest paths and passes:

```bash
mkdir -p references
gh release download v0.1.0 \
  --repo exbiming/pifcmap \
  --pattern 'pifcmap-reference-plant17-v2026.04.23.tar.gz*' \
  --dir references
cd references
sha256sum -c pifcmap-reference-plant17-v2026.04.23.tar.gz.sha256
tar -xzf pifcmap-reference-plant17-v2026.04.23.tar.gz
cd ..
pifcmap ref check references/pifcmap-reference-plant17-v2026.04.23
```
