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

## Mutation Mode

```bash
pifcmap \
  -im proteins.fa \
  -o mutation_out \
  -k 100
```

For pre-called IDRs, add `-m idr`. The `-k/--mutants` value is per IDR, not per protein. Mutation mode reuses the same reference, pIFC cutoff, selected-species display, thread, and scramble options as prediction mode.

## Important Flags

- `-i, --input`: input FASTA path or one raw single protein/IDR sequence.
- `-im, --input-mutation`: mutation mode input FASTA path or one raw single protein/IDR sequence.
- `-m, --mode {idr,prot,protein}`: input sequence type, default `prot`.
- `-o, --output-path`: output folder for result files; relative and absolute paths are supported.
- `-r, --reference`: reference preset name or reference directory path, default `plant17_v2026.04.23`.
- `-t, --threads`: worker processes.
- `-n, --num-scrambles`: NARDINI-style scramble count; validated default `100000`.
- `-s, --selected-species`: comma-separated selected Plant17 reference species for cluster/function output; accepts pIFCmap labels, scientific names, or UniProt official abbreviations. See `docs/species.md` for the complete table.
- `-p, --pifc-cutoff`: formal pIFC call threshold, default `0.85`.
- `-c, --min-cluster-score`: display filter for cluster hits only.
- `-k, --mutants`: mutation mode only; number of mutants to generate per IDR.
- `--prefix`: output prefix for user-facing files, default `pifcmap`.
- `-v, --verbose`: print the backend command.
- `--version`: check core Python runtime dependencies, then print the pIFCmap version.
- `-h, --help`: show help.

Cluster/function output is global by default. When `-s/--selected-species` is supplied, pIFCmap reports up to three cluster/function hits within each selected reference species. Two selected species can therefore yield up to six rows per query. pIFC prediction always uses the full frozen reference panel and is unchanged by `-s`.

Global output displays up to three cluster/function hits per query; selected-species output displays up to three per query per selected species.

Changing `-p/--pifc-cutoff` or `-n/--num-scrambles` from the validated defaults is supported, but emits a warning and is marked as an override in run metadata.

Mutation mode sorts `pifcmap_mutation_report.tsv` by predicted effect. It uses conservative Colab-derived grammar mutations: patterning rearrangements are prioritized, R/K and E/D ratio mutations use 50%, 75%, and 100% intensity candidates, and automatic amino-acid fraction replacement is disabled by default.

For the default `plant17_v2026.04.23` reference, `ORYSI` uniquely means `osat_zs97`; other indica rice assemblies are not valid selected-species targets in this release.

## Reference Management

```bash
pifcmap ref list
pifcmap ref install plant17_v2026.04.23
pifcmap ref check plant17_v2026.04.23
pifcmap ref register plant17_v2026.04.23 references/pifcmap-reference-plant17-v2026.04.23
```

`pifcmap ref register` accepts only a preset name, not a path-like name. Use the second argument for the reference directory path.
`pifcmap ref install` is the standard way to pre-install the default Plant17 reference; prediction also runs it automatically when needed. Installation verifies the reference before reporting success.
