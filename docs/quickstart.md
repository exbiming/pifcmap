# Quickstart

```bash
pifcmap --help
pifcmap ref -h
pifcmap predict -i query.fa -o out -m idr -r /path/to/reference_bundle
```

Reference registration:

```bash
pifcmap ref register plant17_v2026.04.23 /path/to/reference_bundle
pifcmap ref list
pifcmap ref check plant17_v2026.04.23
```

Canonical server example:

```bash
pifcmap predict \
  -i query.fa \
  -o outdir \
  -m idr \
  -r plant17_v2026.04.23 \
  -C global \
  -K 3 \
  -P 0.85 \
  -n 100000 \
  -t 20
```

Protein-input example:

```bash
pifcmap predict \
  -i proteins.fa \
  -o outdir \
  -m prot \
  -r /path/to/reference_bundle \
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
