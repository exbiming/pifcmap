# Reference Bundles

`pIFCmap` keeps software code and reference bundles separate.

## Register

```bash
pifcmap ref register plant17_v2026.04.23 /path/to/reference_bundle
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

Current note: the internal server reference still records absolute paths for several source tables. It is valid on the project server, but a public release should ship a portable self-contained reference bundle.
