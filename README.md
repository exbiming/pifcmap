# pIFCmap

`pIFCmap` maps plant intrinsically disordered regions (IDRs) to a frozen pan-plant IDR grammar atlas and reports related plant IDR Functional Classes (pIFCs).

Use it when you have plant IDR sequences, or full-length plant proteins, and want a reproducible first-pass answer to:

- Which reference plant grammar clusters are closest to my IDR?
- What GO/KEGG functions are associated with those reference clusters?
- Does my IDR look like one of the frozen pIFC classes?

`pIFCmap` is a sequence-level predictor. It is not a replacement for rebuilding the full species-level stage01-stage08 atlas from a complete proteome.

## Status

Current release state: private GitHub release.

Current software version: `1.2.2`.

Implemented:

- installable Python package
- `pifcmap` command-line interface
- IDR FASTA prediction
- full-length protein FASTA prediction through a bundled patched MobiDB-lite runtime
- automatic default Plant17 reference installation, registration, and validation
- portable Plant17 reference bundle as a GitHub Release asset

Not yet complete:

- public release wording
- Bioconda submission
- final manuscript citation

## Inputs

`pifcmap` supports two input modes:

- default / `-m prot`: the FASTA records are full-length proteins; pIFCmap first calls IDRs with the bundled patched MobiDB-lite runtime.
- `-m idr`: the FASTA records are already IDR sequences.

The `-i/--input` value can be a FASTA file path or one raw single protein sequence. Multiple sequences must be provided as FASTA. Input FASTA files are validated before prediction; if any record is malformed or contains unsupported residues, the run stops and reports the line/record that failed.

## Download And Install

Version 1.2.2 is distributed as a Linux x86-64 wheel for Python 3.10-3.11. The repository is currently private, so GitHub CLI must be authenticated before downloading Release assets.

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

The frozen Plant17 reference is stored separately in the `reference-assets` GitHub Release and is installed automatically on first prediction. For the private release, make sure GitHub CLI is available in `PATH` and authenticated with access to `exbiming/pifcmap`.

`matplotlib-base` is included because `localcider==0.1.21` imports it. Some low-level packages such as `xorg-libxau` and `xorg-libxdmcp` may appear during conda installation as indirect `matplotlib-base` dependencies; they are not pIFCmap feature modules.

Release validation must run against an installed wheel from a directory outside the source checkout. `scripts/run_release_smoke_tests.sh` exercises protein, IDR, and mutation modes plus common invalid-input cases.

## Quick Smoke Test

Run the bundled protein-mode example first. The output path is optional; if `-o/--output-path` is omitted, pIFCmap writes results into the current working directory.

```bash
pifcmap \
  -i tests/data/mini_protein.fa \
  -o output_path \
  -p 0.85 \
  -n 100000 \
  -t 8
```

After this passes, replace `tests/data/mini_protein.fa` with your own protein FASTA and choose your own `output_path`. Both input and output paths can be relative or absolute. For pre-called IDR FASTA, add `-m idr`.

## Predict A Single Sequence

For one protein sequence, you can pass the sequence directly:

```bash
pifcmap -i AAAAAAAAAADDDDDDDDDD -o output_path
```

For multiple sequences, use FASTA.

## Generate IDR Grammar Mutants

Mutation mode uses the same prediction engine as normal pIFCmap, then generates conservative IDR grammar mutants and re-predicts them. The `-k/--mutants` value is per IDR, not per protein. If a protein contains three IDRs and `-k 100` is used, pIFCmap attempts to generate 100 mutants for each IDR.

```bash
pifcmap -im proteins.fa -o mutation_out -k 100
```

For pre-called IDR FASTA:

```bash
pifcmap -im my_idrs.fa -o mutation_out -m idr -k 100
```

Mutation mode writes `pifcmap_mutation_report.tsv`, `pifcmap_mutants.fasta`, `pifcmap_mutation_wt_summary.tsv`, and `pifcmap_mutation_run_metadata.json`. The report is sorted by predicted mutation effect, so the first rows are the highest-priority experimental candidates.

## Bundled MobiDB-lite

pIFCmap bundles a patched MobiDB-lite 4.0 runtime, so users do not install MobiDB-lite separately. The bundled copy keeps MobiDB-lite's predictor logic and consensus thresholds, and adds pIFCmap integration plus a small robustness patch in `consensus.py` so a failed sub-predictor returning `None` does not crash the full protein-mode run. pIFCmap also performs FASTA validation before invoking MobiDB-lite and parses its InterPro-style output into the stage09 predictor.

## Main Outputs

User-facing files use the selected prefix, default `pifcmap`:

- `pifcmap_cluster_predictions.tsv`: top reference cluster/function hits.
- `pifcmap_summary.tsv`: one-row-per-query summary.
- `pifcmap_pifc_candidates.tsv`: candidate pIFC scores.
- `pifcmap_pifc_calls.tsv`: formal pIFC calls after the cutoff.
- `pifcmap_run_metadata.json`: command and reference metadata.

The pIFC prediction always uses the full frozen 17-species reference panel. Cluster/function output is global by default. With `-s/--selected-species`, pIFCmap reports up to three cluster/function hits separately for each selected reference species; multiple selected species can therefore produce more than three rows per query. `-s` accepts the Plant17 pIFCmap label, scientific name, or UniProt official abbreviation; see `docs/species.md` for the full table. In the default reference, `ORYSI` uniquely means `osat_zs97`.

## Common Options

- `-i, --input`: input FASTA path or one raw single protein/IDR sequence.
- `-im, --input-mutation`: mutation mode input FASTA path or one raw single protein/IDR sequence.
- `-p, --pifc-cutoff`: formal pIFC call threshold, default `0.85`.
- `-o, --output-path`: result folder; created automatically if it does not exist.
- `-k, --mutants`: mutation mode only; number of mutants to generate per IDR.
- `-m, --mode`: input type, default `prot`; use `-m idr` for pre-called IDR FASTA.
- `-s, --selected-species`: comma-separated Plant17 reference species for cluster/function output; accepts pIFCmap labels, scientific names, or UniProt official abbreviations.
- `-t, --threads`: worker processes.
- `-n, --num-scrambles`: NARDINI-style scramble count; the validated default is `100000`.
- `-c, --min-cluster-score`: display filter for cluster output only; it does not change pIFC prediction.
- `--prefix`: output prefix for user-facing files, default `pifcmap`.
- `-v, --verbose`: print the backend command for debugging.
- `--version`: check core Python runtime dependencies, then print the pIFCmap version.
- `-h, --help`: show help.

## Troubleshooting

- Default reference install fails: confirm GitHub CLI is installed, authenticated, and has access to the private repository; then run `pifcmap ref install plant17_v2026.04.23`. A successful install prints an `ok` reference integrity summary.
- Custom reference not found: run `pifcmap ref list`, `pifcmap ref check plant17_v2026.04.23`, or pass a valid reference directory path with `-r`.
- Input FASTA fails before prediction: fix the reported line/record; pIFCmap stops the full run if any FASTA record is malformed.
- Some IDRs are missing from IDR-mode output: check `input_idrs/input_idrs_rejected_bad_residue.tsv` for unsupported residues.
- Selected-species output fails: check `-s/--selected-species`, for example `-s ARATH,ORYSJ`; see `docs/species.md` for valid Plant17 names.
- Command-line parsing fails: run `pifcmap -h`.
- Reusing an output directory is allowed. Known same-prefix outputs from the preceding run are cleared before new input is processed, and `pifcmap_run_metadata.json` records input hashes, reference identity, runtime versions, and the parameters used for the current run.
- Non-default `-p/--pifc-cutoff` or `-n/--num-scrambles` values are allowed, but pIFCmap prints a warning and records them as user overrides in metadata.

## More Documentation

- `docs/quickstart.md`: shortest end-to-end example.
- `docs/installation.md`: install and reference setup details.
- `docs/cli.md`: command-line option summary.
- `docs/species.md`: valid Plant17 species labels, scientific names, and UniProt official abbreviations for `-s`.
- `docs/outputs.md`: output file meanings.
- `docs/reference.md`: reference bundle management.
- `docs/versioning.md`: software and reference versioning policy.

## Citation

Citation information will be updated after manuscript submission. Until then, cite the versioned software release described in `CITATION.cff`.

## License

pIFCmap source code is MIT licensed. The bundled MobiDB-lite runtime is a GPL-2.0 third-party component; see `THIRD_PARTY_LICENSES.md`.
