from __future__ import annotations

from pathlib import Path


BACKEND_GENERATED_PATHS = [
    "stage09_user_cluster_predictions.tsv",
    "stage09_user_summary.tsv",
    "stage09_summary.tsv",
    "per_query_pifc_candidates.tsv",
    "per_query_pifc_calls.tsv",
    "per_species_top3_clusters.tsv",
    "per_species_nearest_clusters.tsv",
    "per_query_summary.tsv",
    "per_all_reference_clusters.tsv.gz",
    "per_species_query_90d.tsv.gz",
    "reference_cluster_function_lookup.tsv",
    "stage09_cluster_scope_species.tsv",
    "run_metadata.json",
    "derived_idrs/query_input_upper.fasta",
    "derived_idrs/query_input.interpro_extra.tsv",
    "derived_idrs/mobidb.stdout.log",
    "derived_idrs/mobidb.stderr.log",
    "derived_idrs/derived_idrs_main.tsv",
    "derived_idrs/derived_extra_feature_summary.tsv",
    "derived_idrs/derived_idr_qc_summary.tsv",
    "derived_idrs/derived_idrs_clean.tsv",
    "derived_idrs/derived_idrs_clean.fasta",
    "input_idrs/input_idrs_clean.tsv",
    "input_idrs/input_idrs_rejected_bad_residue.tsv",
    "input_idrs/input_idrs_clean.fasta",
]

PREPARED_INPUT_PATHS = [
    "pifcmap_input/validated_input.fasta",
    "pifcmap_input/query_from_sequence.fasta",
]

PUBLIC_OUTPUT_SUFFIXES = [
    "cluster_predictions.tsv",
    "summary.tsv",
    "pifc_candidates.tsv",
    "pifc_calls.tsv",
    "run_metadata.json",
]

MUTATION_OUTPUT_SUFFIXES = [
    "mutation_wt_summary.tsv",
    "mutation_report.tsv",
    "mutants.fasta",
    "mutation_run_metadata.json",
]


def _remove_file(path: Path) -> None:
    if path.exists() or path.is_symlink():
        if not path.is_file() and not path.is_symlink():
            raise IsADirectoryError(f"Refusing to remove generated-file path because it is a directory: {path}")
        path.unlink()


def clear_backend_outputs(output_dir: Path) -> None:
    for relative_path in BACKEND_GENERATED_PATHS:
        _remove_file(output_dir / relative_path)


def clear_prepared_inputs(output_dir: Path) -> None:
    for relative_path in PREPARED_INPUT_PATHS:
        _remove_file(output_dir / relative_path)


def clear_public_outputs(output_dir: Path, prefix: str) -> None:
    for suffix in PUBLIC_OUTPUT_SUFFIXES:
        _remove_file(output_dir / f"{prefix}_{suffix}")


def clear_mutation_outputs(output_dir: Path, prefix: str) -> None:
    for suffix in MUTATION_OUTPUT_SUFFIXES:
        _remove_file(output_dir / f"{prefix}_{suffix}")
