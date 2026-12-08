# Quickstart

After [installing v1.2.2](installation.md), run either example below. The first run downloads and verifies the Plant17 reference if it has not already been installed. The example sequences are synthetic and illustrate the two input modes.

## Map a known IDR

Download [example_idr.fa](https://raw.githubusercontent.com/exbiming/pifcmap/v1.2.2/examples/example_idr.fa), then run:

```bash
pifcmap -i example_idr.fa -m idr -o idr_results
```

With the default settings, `idr_results/pifcmap_summary.tsv` contains one row for `example_idr` and `idr_results/pifcmap_cluster_predictions.tsv` lists three ranked reference states. This query has one candidate but no formal assignment. A calls file with column headers but no result rows is a valid no-call outcome.

## Start with a full-length protein

Download [example_protein.fa](https://raw.githubusercontent.com/exbiming/pifcmap/v1.2.2/examples/example_protein.fa), then run:

```bash
pifcmap -i example_protein.fa -o protein_results
```

With the default settings, this example yields one IDR, three ranked reference states, and one formal assignment. The IDR is listed in `protein_results/pifcmap_summary.tsv`, and the accepted class is in `protein_results/pifcmap_pifc_calls.tsv`. Other proteins may yield several IDRs or none. If no IDR is found, consult the run status before interpreting the absence of a prediction.

## Use your own sequences

Replace an example with your FASTA and choose a new output directory. Use a unique identifier for each FASTA record. See [outputs](outputs.md) for the distinction between a ranked neighbor, a candidate class, and a formal pIFC call, or see the [CLI guide](cli.md) for additional options.
