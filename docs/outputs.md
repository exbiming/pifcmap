# Outputs

`pIFCmap predict` writes the original stage09 audit outputs and user-facing files with the selected prefix.

Main user-facing files:

- `<prefix>_cluster_predictions.tsv`
- `<prefix>_summary.tsv`
- `<prefix>_pifc_candidates.tsv`
- `<prefix>_pifc_calls.tsv`
- `<prefix>_run_metadata.json`

The cluster output may be filtered by `--min-cluster-score`. When this filter is used, the user-facing summary is rebuilt so that the best-cluster columns match the filtered cluster table.

The pIFC output is not controlled by `--cluster-scope`; pIFC prediction always uses the full frozen 17-species reference panel.
