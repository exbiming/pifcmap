# pIFCmap

`pIFCmap` maps plant intrinsically disordered regions (IDRs) onto a frozen cross-species grammar atlas and reports related plant IDR Functional Classes (pIFCs).

This repository contains the command-line software wrapper around the frozen stage09 predictor. The reference bundle is distributed separately so that code versions and atlas versions remain explicit.

## Status

Current release state: private pre-release.

Implemented:

- installable Python package
- `pifcmap` console command
- `pifcmap predict`
- `pifcmap ref list`
- `pifcmap ref check`
- `pifcmap ref register`
- IDR-mode prediction
- protein-mode prediction through an explicitly supplied patched MobiDB-lite runtime

Not yet public-release complete:

- Bioconda submission
- paper citation

## Install

```bash
git clone git@github.com:exbiming/pifcmap.git
cd pifcmap
git checkout v0.1.0
mamba env create -f environment.yml
conda activate pifcmap
pifcmap --version
```

## Reference Setup

The frozen reference bundle is not embedded in this source repository. The private `v0.1.0` GitHub Release includes:

- `pifcmap-reference-plant17-v2026.04.23.tar.gz`
- `pifcmap-reference-plant17-v2026.04.23.tar.gz.sha256`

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

## Predict IDRs

```bash
pifcmap predict \
  -i tests/data/mini_idr.fa \
  -o pifcmap_out \
  -m idr \
  -r plant17_v2026.04.23 \
  -C global \
  -K 3 \
  -P 0.85 \
  -n 100000 \
  -t 8
```

Replace `tests/data/mini_idr.fa` with your own IDR FASTA after this smoke test passes.

## Predict Full-Length Proteins

Protein mode requires a validated patched MobiDB-lite entry point.

```bash
pifcmap predict \
  -i proteins.fa \
  -o pifcmap_out \
  -m prot \
  -r plant17_v2026.04.23 \
  --mobidb-bin /path/to/mobidb_lite/__main__.py
```

## Main Outputs

- `pifcmap_cluster_predictions.tsv`
- `pifcmap_summary.tsv`
- `pifcmap_pifc_candidates.tsv`
- `pifcmap_pifc_calls.tsv`
- `pifcmap_run_metadata.json`

## Important Parameters

- `-P, --pifc-cutoff`: formal pIFC call threshold, default `0.85`
- `-C, --cluster-scope`: cluster/function output scope
- `-S, --selected-species`: selected reference species for near-relative cluster output
- `-K, --cluster-topk`: user-facing cluster hit count, current range `1-3`
- `-t, --threads`: worker processes
- `-n, --num-scrambles`: NARDINI-style scramble count

## Citation

Citation information will be added after manuscript submission or release.

## License

MIT License.
