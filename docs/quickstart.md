# Quickstart

This is the shortest end-to-end path for a private Release user on Linux/WSL x86-64 with Python 3.10-3.11.

## 1. Install

```bash
gh release download v1.2.2 \
  --repo exbiming/pifcmap \
  --pattern 'pifcmap-1.2.2-py3-none-linux_x86_64.whl' \
  --pattern 'pifcmap-v1.2.2-linux-64-environment.yml'
mamba env create -n pifcmap -f pifcmap-v1.2.2-linux-64-environment.yml
conda activate pifcmap
python -m pip install ./pifcmap-1.2.2-py3-none-linux_x86_64.whl --no-deps
pifcmap --version
```

## 2. Run The Bundled Protein Smoke Test

The first run automatically installs the default `plant17_v2026.04.23` reference from GitHub Release assets if it is not already present. While the repository is private, `gh` must be installed, authenticated, and authorized for `exbiming/pifcmap`.

```bash
pifcmap \
  -i tests/data/mini_protein.fa \
  -o output_path \
  -p 0.85 \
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
  -p 0.85 \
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

## 5. Generate Grammar Mutants

Use `-im` instead of `-i` and set `-k/--mutants`. The mutant count is per IDR.

```bash
pifcmap \
  -im proteins.fa \
  -o mutation_out \
  -k 100
```

The main mutation files are:

- `mutation_out/pifcmap_mutation_report.tsv`
- `mutation_out/pifcmap_mutants.fasta`
- `mutation_out/pifcmap_mutation_wt_summary.tsv`
- `mutation_out/pifcmap_mutation_run_metadata.json`

`pifcmap_mutation_report.tsv` is sorted by predicted effect, so the first rows are the strongest mutant candidates.

Notes:

- Protein mode is the default and uses the bundled patched MobiDB-lite runtime.
- Global cluster/function output reports up to three hits per query.
- `-s/--selected-species` reports up to three hits per query for each selected Plant17 species; omit it for global output and see `docs/species.md` for valid labels, scientific names, and UniProt codes.
- `-c/--min-cluster-score` filters displayed cluster hits only; it does not change pIFC prediction.
- Use `pifcmap ref install plant17_v2026.04.23` only if you want to install the default reference before the first prediction.
- If a command fails to parse, run `pifcmap -h`.
