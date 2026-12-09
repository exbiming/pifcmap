# Map your first IDR

After [installation](installation.md), try the example that matches your input. Both use short synthetic sequences. The first run downloads Plant17; subsequent runs reuse it.

## I have an IDR sequence

```bash
curl -fLO https://raw.githubusercontent.com/exbiming/pifcmap/v1.2.2/examples/example_idr.fa
pifcmap -i example_idr.fa -m idr -o idr_results
```

Open `idr_results/pifcmap_summary.tsv`. For `example_idr`, the best-matching group comes from japonica rice (`osat_jap`). The `top_pifc_candidate` is `pIFC-002`, but `pifc_call` is blank: the sequence resembles this class without meeting the cutoff for assignment. You can still examine all three ranked matches and their annotations in `idr_results/pifcmap_cluster_predictions.tsv`.

## I have a full-length protein

```bash
curl -fLO https://raw.githubusercontent.com/exbiming/pifcmap/v1.2.2/examples/example_protein.fa
pifcmap -i example_protein.fa -o protein_results
```

Here MobiDB-lite finds one IDR, `example_protein_1`. In `protein_results/pifcmap_summary.tsv`, both `top_pifc_candidate` and `pifc_call` read `pIFC-002`: this IDR meets the assignment cutoff.

## Try your own sequences

Replace the example FASTA with your file and choose a new output directory. Use the 20 standard amino acid letters and give each FASTA record a unique identifier (the first word after `>`). A file can contain multiple proteins or multiple IDRs; choose the input mode for the whole file.

For help interpreting your results, see the [output guide](outputs.md).
