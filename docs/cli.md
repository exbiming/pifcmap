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
  -p 0.85 \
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

- `-i, --input`: input FASTA path or one raw single protein/IDR sequence.
- `-m, --mode {idr,prot,protein}`: input sequence type, default `prot`.
- `-o, --output-path`: output folder for result files; relative and absolute paths are supported.
- `-r, --reference`: reference preset name or reference directory path, default `plant17_v2026.04.23`.
- `-t, --threads`: worker processes.
- `-n, --num-scrambles`: NARDINI-style scramble count; validated default `100000`.
- `-s, --selected-species`: comma-separated selected Plant17 reference species for cluster/function output; accepts pIFCmap labels, scientific names, or UniProt official abbreviations. See `docs/species.md` for the complete table.
- `-p, --pifc-cutoff`: formal pIFC call threshold, default `0.85`.
- `-c, --min-cluster-score`: display filter for cluster hits only.
- `--prefix`: output prefix for user-facing files, default `pifcmap`.
- `-v, --verbose`: print the backend command.
- `--version`: print the pIFCmap version.
- `-h, --help`: show help.

Cluster/function output is global by default. When `-s/--selected-species` is supplied, pIFCmap reports cluster/function hits within the selected reference species. pIFC prediction always uses the full frozen reference panel.

pIFCmap always displays the top 3 cluster/function hits in the public output.

For the default `plant17_v2026.04.23` reference, `ORYSI` uniquely means `osat_zs97`; other indica rice assemblies are not valid selected-species targets in this release.

## Reference Management

```bash
pifcmap ref list
pifcmap ref install plant17_v2026.04.23
pifcmap ref check plant17_v2026.04.23
pifcmap ref register plant17_v2026.04.23 references/pifcmap-reference-plant17-v2026.04.23
```

`pifcmap ref register` accepts only a preset name, not a path-like name. Use the second argument for the reference directory path.
`pifcmap ref install` is the standard way to pre-install the default Plant17 reference; prediction also runs it automatically when needed.
