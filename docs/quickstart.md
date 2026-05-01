# Quickstart

This is the shortest end-to-end path for a private pre-release user.

## 1. Install

```bash
git clone git@github.com:exbiming/pifcmap.git
cd pifcmap
git checkout v0.1.0
mamba env create -f environment.yml
conda activate pifcmap
pifcmap --version
```

## 2. Download The Reference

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
pifcmap ref list
pifcmap ref check plant17_v2026.04.23
```

If you do not use `gh`, download the `.tar.gz` and `.sha256` files from the private GitHub Release page, place both files under `references/`, and continue from `sha256sum -c`.

## 3. Run The Bundled IDR Smoke Test

```bash
pifcmap predict \
  -i tests/data/mini_idr.fa \
  -o pifcmap_smoke_out \
  -m idr \
  -r plant17_v2026.04.23 \
  -C global \
  -K 3 \
  -P 0.85 \
  -n 100000 \
  -t 8
```

The main result files are:

- `pifcmap_smoke_out/pifcmap_cluster_predictions.tsv`
- `pifcmap_smoke_out/pifcmap_summary.tsv`
- `pifcmap_smoke_out/pifcmap_pifc_candidates.tsv`
- `pifcmap_smoke_out/pifcmap_pifc_calls.tsv`
- `pifcmap_smoke_out/pifcmap_run_metadata.json`

## 4. Run Your Own IDR FASTA

```bash
pifcmap predict \
  -i my_idrs.fa \
  -o my_idr_prediction_out \
  -m idr \
  -r plant17_v2026.04.23 \
  -C global \
  -K 3 \
  -P 0.85 \
  -n 100000 \
  -t 8
```

## 5. Optional Full-Length Protein Mode

Protein mode first calls IDRs with a validated patched MobiDB-lite entry point:

```bash
pifcmap predict \
  -i proteins.fa \
  -o protein_prediction_out \
  -m prot \
  -r plant17_v2026.04.23 \
  --mobidb-bin /path/to/mobidb_lite/__main__.py
```

Notes:

- `--mode` and `--input-type` are compatibility aliases; if both are supplied they must agree.
- `--cluster-topk` is limited to `1-3` in this release.
- `--min-cluster-score` filters displayed cluster hits only; it does not change pIFC prediction.
