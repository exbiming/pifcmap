# CLI

## Basic Commands

```bash
pifcmap --help
pifcmap predict -h
pifcmap ref -h
```

## IDR Prediction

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

## Protein Prediction

```bash
pifcmap predict \
  -i proteins.fa \
  -o protein_prediction_out \
  -m prot \
  -r plant17_v2026.04.23 \
  --mobidb-bin /path/to/mobidb_lite/__main__.py
```

## Important Flags

- `-m, --mode {idr,prot,protein}`: input sequence type.
- `--input-type {idr,protein}`: compatibility alias for `--mode`.
- `-r, --reference`: reference preset name or reference directory path.
- `-t, --threads`: worker processes.
- `-n, --num-scrambles`: NARDINI-style scramble count; validated default `100000`.
- `-C, --cluster-scope {global,selected,selected-species,selected_species}`: cluster/function output scope.
- `-S, --selected-species`: comma-separated selected reference species; required with selected cluster scope.
- `-K, --cluster-topk`: number of displayed cluster hits, current range `1-3`.
- `-P, --pifc-cutoff`: formal pIFC call threshold, default `0.85`.
- `-M, --min-cluster-score`: display filter for cluster hits only.
- `--prefix`: output prefix for user-facing files, default `pifcmap`.

`--mode` and `--input-type` must agree if both are supplied.

## Reference Management

```bash
pifcmap ref list
pifcmap ref check plant17_v2026.04.23
pifcmap ref register plant17_v2026.04.23 references/pifcmap-reference-plant17-v2026.04.23
```

`pifcmap ref register` accepts only a preset name, not a path-like name. Use the second argument for the reference directory path.
