# Read a prediction

Start with `pifcmap_summary.tsv` in your output directory. Each mapped IDR has a `query_id` that you can use to find its rows in the other tables. A protein with several mapped IDRs has a row for each region.

## Which reference groups resemble my IDR?

Look up the IDR in `pifcmap_cluster_predictions.tsv`. Each row describes a reference group (cluster); `species` and `nearest_cluster_label` identify it together. Read the rows in `prediction_rank` order, starting at 1. The `go_bp_terms`, `go_mf_terms`, `go_cc_terms` and `kegg_terms` columns list the biological processes, molecular functions, cellular components and pathways associated with **that reference group**. These are leads for interpreting the query.

By default, the table shows up to three matches across Plant17. If you select species with `-s`, it shows up to three **per selected species**, ranked within each species. The `-c` option hides matches below a chosen cluster score. The summary reflects the matches shown.

## Was my IDR assigned to a cross-species class?

Read `pifc_call` in the summary. A class ID here is an accepted assignment. A blank means the query was mapped but not assigned a class, even if `top_pifc_candidate` names one. Plant17 uses all 17 reference proteomes for this decision, including when you select species for the match table.

| To find… | Open | Look for |
| --- | --- | --- |
| Possible classes, including those below the cutoff | `pifcmap_pifc_candidates.tsv` | `pifc_id` and `pifc_acceptance_score` |
| Accepted assignments only | `pifcmap_pifc_calls.tsv` | An entry for your `query_id`; a header-only file means no assignments in the run |
| Software version, reference and settings | `pifcmap_run_metadata.json` | The [details to report](versioning.md) with your results |

The default class acceptance cutoff is 0.85 (`-p`). It applies to the class acceptance score, not the cluster score in the match table.

If the summary instead shows the status `no_query_idr_after_filtering`, no eligible IDR was available to map in the entire run. This differs from mapping an IDR and leaving its class unassigned.

## Compare sequence variants

In [mutation mode](cli.md#compare-sequence-variants), open `pifcmap_mutation_report.tsv`. Each row compares a generated variant with the original IDR. The variants are ranked by changes in the predictions: a change in class assignment takes priority over a change in the best-matching reference group. The order reflects changes in the model output, not measured biological effects.

The variant sequences are in `pifcmap_mutants.fasta`, in report order. The original predictions are in `pifcmap_mutation_wt_summary.tsv`; the settings are in `pifcmap_mutation_run_metadata.json`.

Use a new output directory for each run to keep previous results. The filenames above use the default prefix `pifcmap`; set `--prefix` to change it.
