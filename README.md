# pIFCmap

`pIFCmap` maps plant intrinsically disordered regions (IDRs) to a frozen pan-plant IDR grammar atlas and reports related plant IDR Functional Classes (pIFCs).

Use it when you have plant IDR sequences, or full-length plant proteins, and want a reproducible first-pass answer to:

- Which reference plant grammar clusters are closest to my IDR?
- What GO/KEGG functions are associated with those reference clusters?
- Does my IDR look like one of the frozen pIFC classes?

`pIFCmap` is a sequence-level predictor. It is not a replacement for rebuilding the full species-level stage01-stage08 atlas from a complete proteome.

## Status

Current release state: private pre-release.

Implemented:

- installable Python package
- `pifcmap` command-line interface
- IDR FASTA prediction
- full-length protein FASTA prediction through a supplied patched MobiDB-lite runtime
- local reference bundle registration and validation
- portable Plant17 reference bundle as a GitHub Release asset

Not yet complete:

- public release wording
- Bioconda submission
- final manuscript citation

## Inputs

`pifcmap predict` supports two input modes:

- `-m idr`: the FASTA records are already IDR sequences.
- `-m prot`: the FASTA records are full-length proteins; pIFCmap first calls IDRs with a validated patched MobiDB-lite entry point.

IDR-mode sequences containing unsupported residues, including `*`, `X`, `U`, `Z`, `J`, `B`, or `O`, are rejected before prediction. Clean records in the same FASTA continue to run.

## Install

The current private repository uses SSH access.

```bash
git clone git@github.com:exbiming/pifcmap.git
cd pifcmap
git checkout v0.1.0
mamba env create -f environment.yml
conda activate pifcmap
pifcmap --version
```

The environment file installs pIFCmap itself with `pip -e .`; no separate `pip install -e .` step is needed.

## Download And Register The Reference

The code repository does not contain the frozen Plant17 reference bundle. Download it from the private `v0.1.0` GitHub Release:

- `pifcmap-reference-plant17-v2026.04.23.tar.gz`
- `pifcmap-reference-plant17-v2026.04.23.tar.gz.sha256`

With GitHub CLI:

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
pifcmap ref check plant17_v2026.04.23
```

If `gh` is not available, download the two files from the GitHub Release page after logging in, put them under `references/`, then run the `sha256sum`, `tar`, `ref register`, and `ref check` commands above.

## Quick Smoke Test

Run the bundled IDR example first:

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

After this passes, replace `tests/data/mini_idr.fa` with your own IDR FASTA.

## Predict Full-Length Proteins

Protein mode requires a validated patched MobiDB-lite entry point:

```bash
pifcmap predict \
  -i proteins.fa \
  -o pifcmap_protein_out \
  -m prot \
  -r plant17_v2026.04.23 \
  --mobidb-bin /path/to/mobidb_lite/__main__.py
```

You can also set:

```bash
export PIFCMAP_MOBIDB_BIN=/path/to/mobidb_lite/__main__.py
```

## Main Outputs

User-facing files use the selected prefix, default `pifcmap`:

- `pifcmap_cluster_predictions.tsv`: top reference cluster/function hits.
- `pifcmap_summary.tsv`: one-row-per-query summary.
- `pifcmap_pifc_candidates.tsv`: candidate pIFC scores.
- `pifcmap_pifc_calls.tsv`: formal pIFC calls after the cutoff.
- `pifcmap_run_metadata.json`: command and reference metadata.

The pIFC prediction always uses the full frozen 17-species reference panel. `--cluster-scope` only changes the cluster/function output.

## Common Options

- `-P, --pifc-cutoff`: formal pIFC call threshold, default `0.85`.
- `-C, --cluster-scope`: `global` for all reference species or `selected` for chosen near-relative species.
- `-S, --selected-species`: comma-separated reference species, required with `-C selected`.
- `-K, --cluster-topk`: number of user-facing cluster hits, current range `1-3`.
- `-t, --threads`: worker processes.
- `-n, --num-scrambles`: NARDINI-style scramble count; the validated default is `100000`.
- `-M, --min-cluster-score`: display filter for cluster output only; it does not change pIFC prediction.

## Troubleshooting

- `Reference not found`: run `pifcmap ref list` and `pifcmap ref check plant17_v2026.04.23`, or pass a reference directory path with `-r`.
- `gh release download` fails: confirm GitHub CLI is installed, authenticated, and has access to the private repository.
- Protein mode fails before prediction: provide `--mobidb-bin` or set `PIFCMAP_MOBIDB_BIN`.
- Some IDRs are missing from output: check `input_idrs/input_idrs_rejected_bad_residue.tsv` for unsupported residues.
- `--cluster-scope selected` fails: add `--selected-species`, for example `--selected-species arath,osat_jap`.
- Reusing an output directory is allowed, but inspect `pifcmap_run_metadata.json` to confirm the command and reference used for the current run.

## More Documentation

- `docs/quickstart.md`: shortest end-to-end example.
- `docs/installation.md`: install and reference setup details.
- `docs/cli.md`: command-line option summary.
- `docs/outputs.md`: output file meanings.
- `docs/reference.md`: reference bundle management.

## Citation

Citation information will be added after manuscript submission or release.

## License

MIT License.
