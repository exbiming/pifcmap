# Installation

This document describes the private pre-release install path. Public package channels are not final yet.

## Requirements

- Linux or WSL.
- `mamba` or `conda`.
- Git with SSH access to `git@github.com:exbiming/pifcmap.git`.
- GitHub CLI `gh` for automatic private Release asset download.

## Recommended Fresh Install

```bash
git clone git@github.com:exbiming/pifcmap.git
cd pifcmap
git checkout main
mamba env create -n pifcmap -f environment.yml
bash scripts/install_pifcmap_editable.sh pifcmap
conda activate pifcmap
pifcmap --version
```

The environment file installs runtime dependencies only. The helper script installs pIFCmap from the local source checkout with `pip install -e . --no-build-isolation --no-deps`, then runs `pifcmap --version`, `pip check`, and an import smoke test.

`matplotlib-base` and `biopython` are listed explicitly because `localcider==0.1.21` imports them. Conda may install low-level packages such as `xorg-libxau` and `xorg-libxdmcp` through the `matplotlib-base` dependency chain; those are not pIFCmap-specific feature software.

## Use A Different Environment Name

```bash
mamba env create -n pifcmap1 -f environment.yml
bash scripts/install_pifcmap_editable.sh pifcmap1
conda activate pifcmap1
pifcmap --version
```

## Source Install Into An Existing Environment

Only use this path if you already manage compatible Python dependencies yourself:

```bash
conda activate pifcmap
python -m pip install -e . --no-build-isolation --no-deps
```

## Reference Setup

pIFCmap keeps code and reference data separate. The default `plant17_v2026.04.23` reference is installed automatically on first prediction. You can also install it explicitly:

```bash
pifcmap ref install plant17_v2026.04.23
pifcmap ref check plant17_v2026.04.23
```

By default, reference presets are stored under:

```text
~/.pifcmap/references
```

This global cache lets different project folders reuse the same 17-species reference. To keep the reference under a project folder instead, set another registry root before installing or predicting:

```bash
export PIFCMAP_REFERENCE_ROOT=./pifcmap_references
pifcmap ref install plant17_v2026.04.23
```

## Protein Mode Dependency

Protein mode uses the bundled patched MobiDB-lite runtime. Users do not install MobiDB-lite separately.

```bash
pifcmap -i proteins.fa -o output_path
```

Use `-m idr` only when the input FASTA records are already IDR sequences.

## Validate The Install

```bash
pifcmap --help
pifcmap ref -h
pifcmap -i tests/data/mini_protein.fa -o output_path
```

Then run the smoke test in `docs/quickstart.md`.

## Future Package Channels

- GitHub source repository
- GitHub Release source tarball
- Bioconda recipe submission

The frozen reference bundle will remain separate from the source package.

Software versions and reference bundle versions are independent; see `docs/versioning.md`.
