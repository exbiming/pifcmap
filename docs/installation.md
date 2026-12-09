# Installation

pIFCmap 1.2.2 runs on x86-64 Linux, including Windows Subsystem for Linux (WSL), with Python 3.10 or 3.11. The commands below use Mamba to create a Python 3.11 environment. If you use Conda, replace `mamba env create` with `conda env create`.

## 1. Download the software

Download the three files below into one directory. You can use these commands or download the same files from the [v1.2.2 release page](https://github.com/exbiming/pifcmap/releases/tag/v1.2.2).

```bash
release_url=https://github.com/exbiming/pifcmap/releases/download/v1.2.2
curl -fLO "$release_url/pifcmap-1.2.2-py3-none-linux_x86_64.whl"
curl -fLO "$release_url/pifcmap-v1.2.2-linux-64-environment.yml"
curl -fLO "$release_url/SHA256SUMS"
```

## 2. Verify and install

From the download directory, verify the wheel and environment file. Both should report `OK`:

```bash
sha256sum --ignore-missing -c SHA256SUMS
```

Then create the environment and install the wheel:

```bash
mamba env create -n pifcmap -f pifcmap-v1.2.2-linux-64-environment.yml
conda activate pifcmap
python -m pip install --no-deps ./pifcmap-1.2.2-py3-none-linux_x86_64.whl
pifcmap --version
```

The last command should print `pIFCmap 1.2.2`. The environment already includes the dependencies for both protein and IDR input.

## 3. Run an example

Follow the [quickstart](quickstart.md) to map an example sequence. The first prediction downloads Plant17 (about 94 MiB); later predictions reuse it. To install Plant17 ahead of time or on an offline machine, see the [reference guide](reference.md).
