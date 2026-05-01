# Quickstart

## Install

```bash
git clone git@github.com:exbiming/pifcmap.git
cd pifcmap
git checkout v0.1.0
mamba env create -f environment.yml
conda activate pifcmap
pifcmap --version
```

## Reference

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

## Smoke test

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

Replace `tests/data/mini_idr.fa` with your own IDR FASTA after this smoke test passes.

Protein-input example:

```bash
pifcmap predict \
  -i proteins.fa \
  -o protein_prediction_out \
  -m prot \
  -r plant17_v2026.04.23 \
  --mobidb-bin /path/to/mobidb_lite_main.py
```

Output focus:

- `<prefix>_cluster_predictions.tsv`
- `<prefix>_summary.tsv`
- `<prefix>_pifc_candidates.tsv`
- `<prefix>_pifc_calls.tsv`
- `<prefix>_run_metadata.json`

Notes:

- `--mode` and `--input-type` are compatibility aliases; if both are supplied they must agree.
- `--cluster-topk` is limited to `1-3` in this release because the frozen stage09 reference emits top3 cluster candidates.
- `--min-cluster-score` is a display filter and does not change pIFC prediction.
