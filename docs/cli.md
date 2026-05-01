# CLI

## Prediction

```bash
pifcmap predict -i tests/data/mini_idr.fa -o pifcmap_smoke_out -m idr -r plant17_v2026.04.23
```

Important flags:

- `-m, --mode {idr,prot,protein}`
- `--input-type {idr,protein}`
- `-r, --reference`
- `-t, --threads`
- `-n, --num-scrambles`
- `-C, --cluster-scope {global,selected,selected-species,selected_species}`
- `-S, --selected-species`
- `-K, --cluster-topk`
- `-P, --pifc-cutoff`
- `-M, --min-cluster-score`

`--input-type` is a compatibility alias for `--mode`. If both are supplied, they must describe the same input mode.

## Reference

```bash
pifcmap ref list
pifcmap ref check plant17_v2026.04.23
pifcmap ref register plant17_v2026.04.23 references/pifcmap-reference-plant17-v2026.04.23
```
