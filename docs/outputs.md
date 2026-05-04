# Outputs

`pifcmap` writes backend audit files and user-facing files. Most users should start with the user-facing files, which use the selected prefix. The default prefix is `pifcmap`.

## Main User-Facing Files

- `<prefix>_summary.tsv`: one row per query IDR; best cluster hit, pIFC call, top pIFC candidate, and concise function summaries.
- `<prefix>_cluster_predictions.tsv`: displayed top 3 reference cluster/function hits after optional `-c/--min-cluster-score` filtering.
- `<prefix>_pifc_candidates.tsv`: pIFC candidate scores for each query.
- `<prefix>_pifc_calls.tsv`: formal pIFC calls after the `-p/--pifc-cutoff` threshold.
- `<prefix>_run_metadata.json`: pIFCmap version, reference path, mode, threshold, thread count, and run options.

## Cluster Output

Cluster/function output answers: which frozen reference clusters are closest to the query, and what functions those clusters are associated with.

Important behavior:

- Public output always displays the top 3 cluster/function hits.
- `-c/--min-cluster-score` filters displayed cluster hits only.
- `<prefix>_summary.tsv` is rebuilt after these filters so summary cluster fields match `<prefix>_cluster_predictions.tsv`.
- By default, cluster/function output uses all reference species.
- `-s/--selected-species` reports cluster/function hits within the chosen reference species.

## pIFC Output

pIFC prediction answers: does the query look like one of the frozen plant IDR Functional Classes?

Important behavior:

- pIFC prediction always uses the full frozen 17-species reference panel.
- `-s/--selected-species` does not change pIFC prediction.
- `-p/--pifc-cutoff` controls formal pIFC calls. The default is `0.85`.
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
