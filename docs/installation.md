# Installation

Current pre-release install paths.

## Recommended fresh install

```bash
git clone https://github.com/exbiming/pifcmap.git
cd pifcmap
mamba env create -f environment.yml
conda activate pifcmap
pifcmap --version
```

The environment file installs the package itself with `pip -e .`; no separate `pip install -e .` step is required.

For an isolated test environment name:

```bash
mamba env create -n pifcmap1 -f environment.yml
conda activate pifcmap1
pifcmap --version
```

## Source install into an existing environment

Only use this path if you already manage Python dependencies yourself:

```bash
conda activate pifcmap
pip install -e .
```

## Server-side validated install

The current server validation was done in:

- conda env: `pifcmap`
- code path: `/mnt/usr/xcm/Documents/Plant_IDR_grammer/code/pifcmap`

Validated commands:

```bash
conda run -n pifcmap pifcmap --version
conda run -n pifcmap pifcmap --help
conda run -n pifcmap pifcmap predict -h
conda run -n pifcmap pifcmap ref -h
```

## Reference setup

The first code cut does not download references automatically. Register an existing reference directory:

```bash
pifcmap ref register plant17_v2026.04.23 /path/to/reference_bundle
pifcmap ref check plant17_v2026.04.23
```

By default presets are stored under:

```text
~/.pifcmap/references
```

Override this location with:

```bash
export PIFCMAP_REFERENCE_ROOT=/path/to/reference_root
```

Protein mode also needs a validated patched MobiDB-lite entry point:

```bash
export PIFCMAP_MOBIDB_BIN=/path/to/mobidb_lite/__main__.py
```

## Future package channels

- GitHub source repository
- GitHub release tarball
- Bioconda recipe submission

The frozen reference bundle is not embedded inside the package. Users must supply a reference path or later use a dedicated reference-management workflow.
