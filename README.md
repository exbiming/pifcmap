# pIFCmap

pIFCmap is a command-line tool for comparing plant intrinsically disordered regions (IDRs) with a fixed reference from 17 plant proteomes. It ranks reference IDR states, reports their associated GO and KEGG annotations, and assigns a plant IDR functional class (pIFC) when the evidence meets the assignment threshold.

## Install

**[Download pIFCmap v1.2.2](https://github.com/exbiming/pifcmap/releases/tag/v1.2.2)** for Linux or WSL on x86-64 with Python 3.10 or 3.11. The release includes a wheel and a Mamba/Conda environment file. See the [installation guide](docs/installation.md) for the exact commands.

The [Plant17 reference](https://github.com/exbiming/pifcmap/releases/tag/reference-assets) is downloaded and checked automatically on first use. You can also [install it separately or use it offline](docs/reference.md).

## Run a prediction

For full-length proteins, pIFCmap uses MobiDB-lite to identify IDRs and maps them to the Plant17 reference. Use `-m idr` for sequences that are already IDRs.

```bash
pifcmap -i proteins.fa -o protein_results
pifcmap -i idrs.fa -m idr -o idr_results
```

Both modes accept FASTA input. The [quickstart](docs/quickstart.md) includes downloadable example inputs and explains what to expect from each run.

## Interpret the results

Start with `pifcmap_summary.tsv` for one row per query IDR. `pifcmap_cluster_predictions.tsv` lists the ranked reference states and their functional annotations. `pifcmap_pifc_candidates.tsv` lists possible classes, while `pifcmap_pifc_calls.tsv` contains only accepted assignments.

A query may have informative neighbors or a candidate class without receiving a formal class assignment. A **no-call** means that the evidence did not meet the assignment threshold. Reference annotations suggest functional contexts for the query; they do not establish its function experimentally.

See the [output guide](docs/outputs.md) for file details and the [CLI guide](docs/cli.md) for options, including species-specific neighbor reporting and mutation mode.

## Citation and support

Cite [pIFCmap v1.2.2](https://github.com/exbiming/pifcmap/releases/tag/v1.2.2) using [CITATION.cff](CITATION.cff), and record the reference version reported in your run metadata. Report issues through the [issue tracker](https://github.com/exbiming/pifcmap/issues).

If you use pIFCmap with full-length protein input, please also cite [MobiDB-lite 4.0 (Mehdiabadi et al., 2025)](https://doi.org/10.1093/bioinformatics/btaf297).

The pIFCmap source is distributed under the [MIT license](LICENSE). The bundled MobiDB-lite runtime and its components are covered by the [third-party notices](THIRD_PARTY_LICENSES.md).
