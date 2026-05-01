# Reference Bundles

pIFCmap keeps software code and reference bundles separate so that both versions are explicit.

## Current Reference

The private `v0.1.0` release uses:

- preset name: `plant17_v2026.04.23`
- asset: `pifcmap-reference-plant17-v2026.04.23.tar.gz`
- checksum file: `pifcmap-reference-plant17-v2026.04.23.tar.gz.sha256`

This reference contains the frozen 17-species Plant IDR grammar atlas used by the stage09-backed predictor.

## Download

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
```

If `gh` is not available, download the `.tar.gz` and `.sha256` files from the private GitHub Release page and put them under `references/`.

## Register

```bash
pifcmap ref register plant17_v2026.04.23 references/pifcmap-reference-plant17-v2026.04.23
```

Registration creates a symlink under `~/.pifcmap/references` by default. Use `--copy` if you want to copy the bundle instead of linking it.

## List

```bash
pifcmap ref list
```

## Check

```bash
pifcmap ref check plant17_v2026.04.23
```

`ref check` validates required files, manifest columns, calibration files, and paths recorded in the reference manifest.

You can also check an unregistered reference directory directly:

```bash
pifcmap ref check references/pifcmap-reference-plant17-v2026.04.23
```

## Use Without Registration

Every command that accepts `-r/--reference` can use either a preset name or a directory path:

```bash
pifcmap predict -i my_idrs.fa -o out -m idr -r plant17_v2026.04.23
pifcmap predict -i my_idrs.fa -o out -m idr -r references/pifcmap-reference-plant17-v2026.04.23
```
