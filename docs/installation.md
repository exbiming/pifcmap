# Installation

pIFCmap v1.2.2 supports Linux and Windows Subsystem for Linux (WSL) on x86-64 with Python 3.10 or 3.11. Use Mamba or Conda to install the dependencies. The environment below selects Python 3.11 and includes the dependencies for both input modes.

## Install the released wheel

Download the [wheel, environment file and checksums](https://github.com/exbiming/pifcmap/releases/tag/v1.2.2) in a browser, or run these commands in a working directory:

```bash
release_url=https://github.com/exbiming/pifcmap/releases/download/v1.2.2
curl -fLO "$release_url/pifcmap-1.2.2-py3-none-linux_x86_64.whl"
curl -fLO "$release_url/pifcmap-v1.2.2-linux-64-environment.yml"
curl -fLO "$release_url/SHA256SUMS"
sha256sum --ignore-missing -c SHA256SUMS

mamba env create -n pifcmap -f pifcmap-v1.2.2-linux-64-environment.yml
conda activate pifcmap
python -m pip install --no-deps ./pifcmap-1.2.2-py3-none-linux_x86_64.whl
pifcmap --version
```

Both downloaded files should pass the checksum check, and the last command should report `pifcmap 1.2.2`. If using Conda instead of Mamba, replace `mamba env create` with `conda env create`. The wheel is installed with `--no-deps` because the environment already provides the required versions. Neither checkout of the source code nor a GitHub account is required.

## Set up Plant17

The first prediction downloads and validates the Plant17 reference automatically. To download it before running a prediction:

```bash
pifcmap ref install plant17_v2026.04.23
```

The reference archive is approximately 94 MiB and is shared across runs. For an offline installation, a mirror, or a different location for the extracted files, follow the [reference guide](reference.md).

## Run a first example

Follow the [quickstart](quickstart.md) for downloadable FASTA inputs. Full-length protein mode includes the MobiDB-lite runtime. For already identified IDRs, use `-m idr` to skip IDR calling.
