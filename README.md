# pIFCmap

pIFCmap compares plant intrinsically disordered regions (IDRs) by their amino acid composition and the arrangement of residues along the sequence. It matches each query IDR to groups of IDRs in **Plant17**, a reference drawn from 17 plant proteomes.

Each matching group comes from a single species. Its Gene Ontology (GO) terms and KEGG pathways suggest functions to investigate for the query. pIFCmap also reports whether the query can be assigned to one of five cross-species plant IDR functional classes (pIFCs).

## Run your first prediction

[Install pIFCmap 1.2.2](docs/installation.md) on Linux or Windows Subsystem for Linux (WSL), x86-64, with Python 3.10 or 3.11. The first prediction downloads Plant17 automatically. For a machine without internet access, [install Plant17 offline](docs/reference.md#use-plant17-offline).

Choose the command that matches your FASTA input:

```bash
# Full-length proteins: identify IDRs with MobiDB-lite, then map each region.
pifcmap -i proteins.fa -o protein_results

# IDR sequences: map each region directly.
pifcmap -i idrs.fa -m idr -o idr_results
```

The [quickstart](docs/quickstart.md) includes a FASTA file for each example and shows how to read the results.

## Read the results

Open `pifcmap_summary.tsv` in your output directory. For each mapped IDR, it answers two questions:

- **Which reference group is the best match?** `best_cluster_species` and `best_cluster_label` identify the group. Open `pifcmap_cluster_predictions.tsv` for the GO terms and KEGG pathways associated with each ranked match.
- **Was a cross-species class assigned?** An assigned class appears in `pifc_call`. If the field is blank, the IDR remains unassigned; its ranked matches are still available.

See the [output guide](docs/outputs.md) for scores and candidate classes, or the [command-line guide](docs/cli.md) to select reference species or compare sequence variants.

## Citation and support

Use **Cite this repository** on GitHub for the [software citation](CITATION.cff), and [report the software and Plant17 versions](docs/versioning.md) used in your analysis. For full-length protein input, please also cite the tool that identified the IDRs: [MobiDB-lite 4.0 (Mehdiabadi et al., 2025)](https://doi.org/10.1093/bioinformatics/btaf297).

[Report an issue](https://github.com/exbiming/pifcmap/issues) · [pIFCmap license](LICENSE) · [Third-party notices](THIRD_PARTY_LICENSES.md)
