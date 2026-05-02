# Outputs

`pifcmap` writes backend audit files and user-facing files. Most users should start with the user-facing files, which use the selected prefix. The default prefix is `pifcmap`.

## Main User-Facing Files

- `<prefix>_summary.tsv`: one row per query IDR; best cluster hit, pIFC call, top pIFC candidate, and concise function summaries.
- `<prefix>_cluster_predictions.tsv`: displayed reference cluster/function hits after `--cluster-topk` and optional `--min-cluster-score` filtering.
- `<prefix>_pifc_candidates.tsv`: pIFC candidate scores for each query.
- `<prefix>_pifc_calls.tsv`: formal pIFC calls after the `--pifc-cutoff` threshold.
- `<prefix>_run_metadata.json`: pIFCmap version, reference path, mode, threshold, thread count, and run options.

## Cluster Output

Cluster/function output answers: which frozen reference clusters are closest to the query, and what functions those clusters are associated with.

Important behavior:

- `--cluster-topk` controls how many cluster hits are displayed, current range `1-3`.
- `--min-cluster-score` filters displayed cluster hits only.
- `<prefix>_summary.tsv` is rebuilt after these filters so summary cluster fields match `<prefix>_cluster_predictions.tsv`.
- `--cluster-scope global` uses all reference species.
- `--cluster-scope selected` requires `--selected-species` and reports hits within the chosen reference species.

## pIFC Output

pIFC prediction answers: does the query look like one of the frozen plant IDR Functional Classes?

Important behavior:

- pIFC prediction always uses the full frozen 17-species reference panel.
- `--cluster-scope` does not change pIFC prediction.
- `--pifc-cutoff` controls formal pIFC calls. The default is `0.85`.
- Candidates can exist even when there is no formal call.

## Input Validation

FASTA input is validated before prediction. If any record is malformed or contains unsupported residues, pIFCmap stops the run and reports the failing line/record. A normalized copy of valid input is written under:

```text
<output_path>/pifcmap_input/validated_input.fasta
```

If `-i` is a raw single sequence instead of a file path, pIFCmap writes:

```text
<output_path>/pifcmap_input/query_from_sequence.fasta
```

For IDR mode, the backend also records any unexpectedly rejected IDR records under `<output_path>/input_idrs/input_idrs_rejected_bad_residue.tsv`.

## Audit Files

The output directory may also contain backend audit files such as `per_species_top3_clusters.tsv` or `per_query_summary.tsv`. These are useful for debugging and manuscript traceability, but the `<prefix>_*` files are the stable user-facing outputs.
