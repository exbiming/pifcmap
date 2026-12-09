# Command-line guide

Use `pifcmap -i proteins.fa -o results` for full-length proteins. If every record already represents an IDR, add `-m idr`. Both modes accept a FASTA file or a single amino acid sequence. Use a new output directory for each run you want to keep.

## Choose which species to compare

The default search reports up to three reference groups across Plant17. To see the top matches from *each* of two species, for example Arabidopsis and japonica rice, run:

```bash
pifcmap -i idrs.fa -m idr -s ARATH,ORYSJ -o arabidopsis_rice_results
```

This returns up to three matches per species. The cross-species class assignment still uses the full Plant17 reference. See [Plant17 species names and codes](species.md) for all choices.

## Compare sequence variants

To generate variants of each input IDR and rank them by how much their predictions change:

```bash
pifcmap -im idrs.fa -m idr -k 100 -o variant_results
```

`-k 100` requests up to 100 variants **per IDR**. For full-length proteins, omit `-m idr` so MobiDB-lite can identify the regions first. See [how to read the variant report](outputs.md#compare-sequence-variants).

## Options

| Option | Purpose | Default |
| --- | --- | --- |
| `-i, --input` | Map a FASTA file or a single sequence | — |
| `-im, --input-mutation` | Compare variants of a FASTA input or a single sequence; use with `-k` instead of `-i` | — |
| `-m, --mode` | `prot` (or `protein`) for full-length proteins; `idr` for IDRs | `prot` |
| `-o, --output-path` | Directory for results | Current directory |
| `-r, --reference` | [Reference preset or directory](reference.md) | `plant17_v2026.04.23` |
| `-s, --selected-species` | Species to include in the reference-group results (comma-separated) | All Plant17 species |
| `-t, --threads` | Number of worker processes | 8 |
| `-n, --num-scrambles` | Number of shuffled sequences used to score residue patterning for each IDR | 100,000 |
| `-c, --min-cluster-score` | Minimum score for a reference-group match to be displayed | No filter |
| `-p, --pifc-cutoff` | Minimum acceptance score for a cross-species class assignment | 0.85 |
| `-k, --mutants` | Number of variants to request per IDR in mutation mode | Required with `-im` |
| `--prefix` | Filename prefix for result tables and metadata | `pifcmap` |
| `-v, --verbose` | Print the command used to run the predictor | Off |

Changing `-n` or `-p` changes the analysis. pIFCmap flags these changes and records the values in the run metadata. Use `pifcmap --help` for command help, `pifcmap ref -h` for reference management or `pifcmap --version` to check your installation.
