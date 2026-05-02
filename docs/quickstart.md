# Quickstart

This is the shortest end-to-end path for a private pre-release user.

## 1. Install

```bash
git clone git@github.com:exbiming/pifcmap.git
cd pifcmap
git checkout v0.1.0
mamba env create -n pifcmap -f environment.yml
bash scripts/install_pifcmap_editable.sh pifcmap
conda activate pifcmap
pifcmap --version
```

## 2. Run The Bundled Protein Smoke Test

The first run automatically installs the default `plant17_v2026.04.23` reference from GitHub Release assets if it is not already present. For the private pre-release, `gh` must be installed, authenticated, and authorized for `exbiming/pifcmap`.

```bash
pifcmap \
  -i tests/data/mini_protein.fa \
  -o output_path \
  -C global \
  -K 3 \
  -P 0.85 \
  -n 100000 \
  -t 8
```

The main result files are:

- `output_path/pifcmap_cluster_predictions.tsv`
- `output_path/pifcmap_summary.tsv`
- `output_path/pifcmap_pifc_candidates.tsv`
- `output_path/pifcmap_pifc_calls.tsv`
- `output_path/pifcmap_run_metadata.json`

## 3. Run Your Own Protein FASTA

```bash
pifcmap \
  -i proteins.fa \
  -o output_path \
  -C global \
  -K 3 \
  -P 0.85 \
  -n 100000 \
  -t 8
```

## 4. Pre-Called IDR FASTA

Use `-m idr` when the FASTA records are already IDR sequences:

```bash
pifcmap \
  -i my_idrs.fa \
  -o output_path \
  -m idr
```

Notes:

- `--mode` and `--input-type` are compatibility aliases; if both are supplied they must agree.
- Protein mode is the default and uses the bundled patched MobiDB-lite runtime.
- `--cluster-topk` is limited to `1-3` in this release.
- `--min-cluster-score` filters displayed cluster hits only; it does not change pIFC prediction.
- Use `pifcmap ref install plant17_v2026.04.23` only if you want to install the default reference before the first prediction.
