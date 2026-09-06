# Outputs

`pifcmap` writes backend audit files and user-facing files. Most users should start with the user-facing files, which use the selected prefix. The default prefix is `pifcmap`.

## Main User-Facing Files

- `<prefix>_summary.tsv`: one row per query IDR; best cluster hit, pIFC call, top pIFC candidate, and concise function summaries.
- `<prefix>_cluster_predictions.tsv`: displayed reference cluster/function hits after optional `-c/--min-cluster-score` filtering.
- `<prefix>_pifc_candidates.tsv`: pIFC candidate scores for each query.
- `<prefix>_pifc_calls.tsv`: formal pIFC calls after the `-p/--pifc-cutoff` threshold.
- `<prefix>_run_metadata.json`: pIFCmap version, reference path, mode, threshold, thread count, and run options.

## Cluster Output

Cluster/function output answers: which frozen reference clusters are closest to the query, and what functions those clusters are associated with.

Important behavior:

- Global output displays up to three cluster/function hits per query.
- Selected-species output displays up to three hits per query for each selected species, so selecting two species can yield up to six rows per query.
- `-c/--min-cluster-score` filters displayed cluster hits only.
- `<prefix>_summary.tsv` is rebuilt after these filters so summary cluster fields match `<prefix>_cluster_predictions.tsv`.
- By default, cluster/function output uses all reference species.
- `-s/--selected-species` reports cluster/function hits within each chosen reference species.

## pIFC Output

pIFC prediction answers: does the query look like one of the frozen plant IDR Functional Classes?

Important behavior:

- pIFC prediction always uses the full frozen 17-species reference panel.
- `-s/--selected-species` does not change pIFC prediction.
- `-p/--pifc-cutoff` controls formal pIFC calls. The default is `0.85`.
- Candidates can exist even when there is no formal call.

## Mutation Output

Mutation mode is enabled with `-im/--input-mutation` and requires `-k/--mutants`. It first predicts WT IDRs, generates grammar mutants, then re-predicts the mutants with the same reference and user options.

Main mutation files:

- `<prefix>_mutation_report.tsv`: one row per mutant, sorted by predicted effect. The first rows are the highest-priority candidates.
- `<prefix>_mutants.fasta`: mutated IDR sequences in the same order as the report.
- `<prefix>_mutation_wt_summary.tsv`: WT IDR prediction summary before mutation.
- `<prefix>_mutation_run_metadata.json`: mutation rules, hidden defaults, reference, and command metadata.

Important behavior:

- `-k/--mutants` is per IDR, not per protein.
- Protein-mode mutation still analyzes IDRs; full-length proteins are only used to call IDRs with the bundled MobiDB-lite runtime.
- `-s/--selected-species` changes displayed cluster/function hits for WT and mutants, but it does not change mutant generation or pIFC prediction.
- Internal WT and mutant backend outputs are kept under `<output_path>/_pifcmap_internal/` for traceability.

## Input Validation

FASTA input is validated before prediction. Record identifiers must be unique. If any record is malformed, duplicated, or contains unsupported residues, pIFCmap stops the run and reports the failing line/record. A normalized copy of valid input is written under:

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

When an output directory and prefix are reused, pIFCmap removes its known files from the previous run before processing the new input. This prevents a failed rerun from leaving old prediction files that appear current; unrelated user files are not removed.
