# Installation

This document describes the private pre-release install path. Public package channels are not final yet.

## Requirements

- Linux or WSL.
- `mamba` or `conda`.
- Git with SSH access to `git@github.com:exbiming/pifcmap.git`.
- GitHub CLI `gh` for the easiest private Release asset download, or browser access to the private Release page.

## Recommended Fresh Install

```bash
git clone git@github.com:exbiming/pifcmap.git
cd pifcmap
git checkout v0.1.0
mamba env create -f environment.yml
conda activate pifcmap
pifcmap --version
```

The environment file installs pIFCmap itself with `pip -e .`. Do not run a second `pip install -e .` unless you intentionally manage the environment yourself.

## Use A Different Environment Name

```bash
mamba env create -n pifcmap1 -f environment.yml
conda activate pifcmap1
pifcmap --version
```

## Source Install Into An Existing Environment

Only use this path if you already manage compatible Python dependencies yourself:

```bash
conda activate pifcmap
pip install -e .
```

## Reference Setup

pIFCmap keeps code and reference data separate. Download and register the Plant17 reference bundle:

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
pifcmap ref register plant17_v2026.04.23 references/pifcmap-reference-plant17-v2026.04.23
pifcmap ref check plant17_v2026.04.23
```

By default, registered presets are symlinks under:

```text
~/.pifcmap/references
```

To use another registry root:

```bash
export PIFCMAP_REFERENCE_ROOT=/path/to/reference_root
```

## Protein Mode Dependency

IDR mode does not need MobiDB-lite. Protein mode does:

```bash
export PIFCMAP_MOBIDB_BIN=/path/to/mobidb_lite/__main__.py
```

or pass it on each run:

```bash
pifcmap predict -i proteins.fa -o out -m prot -r plant17_v2026.04.23 --mobidb-bin /path/to/mobidb_lite/__main__.py
```

## Validate The Install

```bash
pifcmap --help
pifcmap predict -h
pifcmap ref -h
pifcmap ref check plant17_v2026.04.23
```

Then run the smoke test in `docs/quickstart.md`.

## Future Package Channels

- GitHub source repository
- GitHub Release source tarball
- Bioconda recipe submission

The frozen reference bundle will remain separate from the source package.
