# Installation

This document describes the private GitHub Release install path. Public package channels are not final yet.

## Requirements

- Linux or WSL on x86-64 hardware.
- Python 3.10 or 3.11.
- `mamba` or `conda`.
- Git with SSH access to `git@github.com:exbiming/pifcmap.git`.
- GitHub CLI `gh` for automatic private Release asset download.

## Recommended Fresh Install

```bash
gh release download v1.2.2 \
  --repo exbiming/pifcmap \
  --pattern 'pifcmap-1.2.2-py3-none-linux_x86_64.whl' \
  --pattern 'pifcmap-v1.2.2-linux-64-environment.yml'
mamba env create -n pifcmap -f pifcmap-v1.2.2-linux-64-environment.yml
conda activate pifcmap
python -m pip install ./pifcmap-1.2.2-py3-none-linux_x86_64.whl --no-deps
pifcmap --version
```

The release environment file installs runtime dependencies. The wheel installation uses `--no-deps` so dependency resolution remains controlled by that environment.

`pifcmap --version` also performs a lightweight Python runtime dependency check. If a required Python package is missing or broken, it reports the dependency problem before printing a version.

`matplotlib-base` and `biopython` are listed explicitly because `localcider==0.1.21` imports them. Conda may install low-level packages such as `xorg-libxau` and `xorg-libxdmcp` through the `matplotlib-base` dependency chain; those are not pIFCmap-specific feature software.

## Use A Different Environment Name

```bash
mamba env create -n pifcmap1 -f pifcmap-v1.2.2-linux-64-environment.yml
conda activate pifcmap1
python -m pip install ./pifcmap-1.2.2-py3-none-linux_x86_64.whl --no-deps
pifcmap --version
```

## Source Install Into An Existing Environment

Editable installation is a development-only path and is not the validated release installation:

```bash
conda activate pifcmap
python -m pip install -e . --no-build-isolation --no-deps
```

## Reference Setup

pIFCmap keeps code and reference data separate. The default `plant17_v2026.04.23` reference is installed automatically on first prediction. You can also install it explicitly:

```bash
pifcmap ref install plant17_v2026.04.23
```

`ref install` verifies the installed reference before reporting success and prints an `ok` summary with the installed path, manifest species count, and calibration file count. `pifcmap ref check plant17_v2026.04.23` remains available as an optional later audit command, but it is not required immediately after a successful install.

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

For release validation, invoke the script while `pifcmap` resolves to the installed wheel. The script rejects source-tree imports:

```bash
PIFCMAP_REFERENCE_ROOT=/path/to/pifcmap_references \
scripts/run_release_smoke_tests.sh /path/to/test_output_root
```

This checks protein mode, IDR mode, mutation mode, selected-species output and invariants, default `100000` scrambles, and common invalid-input failures.

## Distribution Channels

- Current: private GitHub source repository and versioned GitHub Release assets.
- Planned: public GitHub distribution and a Bioconda recipe submission.

The frozen reference bundle will remain separate from the source package.

Software versions and reference bundle versions are independent; see `docs/versioning.md`.
