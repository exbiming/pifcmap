# CLI

## Basic Commands

```bash
pifcmap --help
pifcmap ref -h
```

## Protein Prediction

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

## IDR Prediction

```bash
pifcmap \
  -i my_idrs.fa \
  -o output_path \
  -m idr
```

## Important Flags

- `-m, --mode {idr,prot,protein}`: input sequence type, default `prot`.
- `--input-type {idr,protein}`: compatibility alias for `--mode`.
- `-o, --output-path`: output folder for result files; relative and absolute paths are supported.
- `-r, --reference`: reference preset name or reference directory path, default `plant17_v2026.04.23`.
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
pifcmap ref install plant17_v2026.04.23
pifcmap ref check plant17_v2026.04.23
pifcmap ref register plant17_v2026.04.23 references/pifcmap-reference-plant17-v2026.04.23
```

`pifcmap ref register` accepts only a preset name, not a path-like name. Use the second argument for the reference directory path.
`pifcmap ref install` is the standard way to pre-install the default Plant17 reference; prediction also runs it automatically when needed.
