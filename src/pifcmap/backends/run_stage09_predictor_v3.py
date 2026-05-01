#!/usr/bin/env python3

from __future__ import annotations

import argparse
import csv
import gzip
import json
import multiprocessing as mp
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import gmean

from pifcmap.backends.stage09_reference_utils import DEFAULT_PROJECT_ROOT

TOP_K_PER_SPECIES = 3
TOP_K_GLOBAL = 3
PIFC_LOGISTIC_MODEL_FILENAME = "pifc_logistic_l2_balanced_model.tsv"
PIFC_ACCEPTANCE_MODEL_FILENAME = "pifc_pooled_acceptance_model.tsv"
CLUSTER_FUNCTION_RERANKER_MODEL_FILENAME = "stage09_cluster_logistic_numeric_model.tsv"
PIFC_LOGISTIC_CALL_CUTOFF = 0.90
PIFC_ACCEPTANCE_DEFAULT_DECISION_MODE = "top1_only"
PIFC_LOGISTIC_FEATURE_COLUMNS = [
    "score_max",
    "score_top2_mean",
    "score_top3_mean",
    "score_noisy_or",
    "member_conf_max",
    "family_conf_max",
    "support_species_n",
    "support_species_n_conf25",
    "support_species_n_conf50",
    "support_clade_n",
    "support_clade_n_conf25",
    "support_clade_n_conf50",
    "support_row_n",
    "ood_row_fraction",
]
PIFC_ACCEPTANCE_FEATURE_COLUMNS = [
    "pifc_logistic_score",
    "best_support_combined_confidence",
    "member_combined_confidence",
    "family_combined_confidence",
    "support_species_n_conf25",
    "support_clade_n_conf25",
    "support_row_n",
    "ood_row_fraction",
    "query_candidate_n",
    "candidate_rank_within_query",
    "score_gap_from_best",
    "score_margin_to_next",
    "ood_flag_numeric",
    "member_edge_numeric",
    "family_edge_numeric",
]
CLUSTER_PROB_HIGH_MIN = 0.80
CLUSTER_PROB_MEDIUM_MIN = 0.50
CLUSTER_PROB_LOW_MIN = 0.20
CLUSTER_FUNCTION_RERANKER_FEATURE_COLUMNS = [
    "query_length",
    "final_k",
    "cluster_rank_within_species",
    "nearest_centroid_sqdist",
    "second_nearest_centroid_sqdist",
    "d_min",
    "distance_percentile_within_cluster",
    "d_min_percentile_within_cluster",
    "distance_confidence",
    "d_min_confidence",
    "raw_combined_confidence",
    "cluster_support_probability",
    "confidence_score",
    "go_bp_term_n",
    "go_mf_term_n",
    "go_cc_term_n",
    "kegg_term_n",
    "ood_distance_flag",
    "ood_gap_flag",
    "ood_flag",
    "edge_of_support_flag",
]
_WORKER_STATE: dict[str, object] = {}

FUNCTION_SOURCES = {
    "GO_BP": ("go_bp_enrichment_all_clusters.tsv", "go_bp_terms", "go_bp_term_n"),
    "GO_MF": ("go_mf_enrichment_all_clusters.tsv", "go_mf_terms", "go_mf_term_n"),
    "GO_CC": ("go_cc_enrichment_all_clusters.tsv", "go_cc_terms", "go_cc_term_n"),
    "KEGG": ("kegg_enrichment_all_clusters.tsv", "kegg_terms", "kegg_term_n"),
}
STALE_PREDICTION_OUTPUTS = [
    "stage09_user_cluster_predictions.tsv",
    "stage09_user_summary.tsv",
    "per_query_pifc_candidates.tsv",
    "per_query_pifc_calls.tsv",
    "per_species_top3_clusters.tsv",
    "per_species_nearest_clusters.tsv",
    "per_query_summary.tsv",
    "per_all_reference_clusters.tsv.gz",
    "per_species_query_90d.tsv.gz",
    "reference_cluster_function_lookup.tsv",
    "stage09_cluster_scope_species.tsv",
]


def clear_backend_prediction_outputs(output_dir: Path) -> None:
    for name in STALE_PREDICTION_OUTPUTS:
        path = output_dir / name
        if path.exists() or path.is_symlink():
            path.unlink()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Stage09 predictor v3 for plant IDR grammar atlas.")
    parser.add_argument("--input-fasta", required=True)
    parser.add_argument("--idr-input", required=True, choices=["Y", "N"], help="Y = input is IDR FASTA; N = full-length proteins")
    parser.add_argument("--reference-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--project-root", default=str(DEFAULT_PROJECT_ROOT))
    parser.add_argument("--num-scrambles", type=int, default=100000)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--mobidb-bin", default="")
    parser.add_argument("--pifc-cutoff", type=float, default=0.85)
    parser.add_argument(
        "--pool-chunksize",
        type=int,
        default=0,
        help="Multiprocessing chunksize. 0 keeps Python's default; smaller values can improve load balancing for mixed-length IDRs.",
    )
    parser.add_argument(
        "--audit-level",
        choices=["full", "compact"],
        default="full",
        help="full writes all audit matrices; compact skips the largest audit-only files without changing user-facing predictions.",
    )
    parser.add_argument(
        "--cluster-scope",
        choices=["global", "selected_species"],
        default="global",
        help=(
            "Controls only user-facing cluster/function mapping. "
            "global = report the top 3 confidence-ranked reference clusters across all species and clusters; "
            "selected_species = report top 3 clusters within each species named by --selected-species. "
            "pIFC prediction always uses the full 17-species reference panel."
        ),
    )
    parser.add_argument(
        "--selected-species",
        default="",
        help="Comma-separated reference species short names for --cluster-scope selected_species. Multiple species are supported.",
    )
    return parser.parse_args()


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open("r")


def read_fasta(path: Path) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    current_id: str | None = None
    chunks: list[str] = []
    with open_text(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    out.append((current_id, "".join(chunks)))
                current_id = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip().upper())
    if current_id is not None:
        out.append((current_id, "".join(chunks)))
    return out


def write_fasta(path: Path, rows: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for seq_id, seq in rows:
            handle.write(f">{seq_id}\n{seq}\n")


def load_nardini_core(project_root: Path):
    del project_root
    from pifcmap.backends.nardini90_core import (
        ALL_FEATURES,
        BAD_RESIDUES,
        COMPOSITIONAL_FEATURES,
        NUMBA_AVAILABLE,
        PATTERNING_FEATURES,
        compute_compositional_raw,
        compute_patterning_zscores,
        stable_seed_from_key,
    )

    return {
        "ALL_FEATURES": ALL_FEATURES,
        "BAD_RESIDUES": BAD_RESIDUES,
        "COMPOSITIONAL_FEATURES": COMPOSITIONAL_FEATURES,
        "PATTERNING_FEATURES": PATTERNING_FEATURES,
        "PATTERNING_ENGINE_AUTO_SELECTED": "numba" if NUMBA_AVAILABLE else "python",
        "compute_compositional_raw": compute_compositional_raw,
        "compute_patterning_zscores": compute_patterning_zscores,
        "stable_seed_from_key": stable_seed_from_key,
    }


def run_mobidb_and_parse(
    input_fasta: Path,
    output_dir: Path,
    project_root: Path,
    mobidb_threads: int,
    mobidb_bin: str,
) -> tuple[pd.DataFrame, Path]:
    del project_root
    work_dir = output_dir / "derived_idrs"
    work_dir.mkdir(parents=True, exist_ok=True)
    normalized_input_fasta = work_dir / "query_input_upper.fasta"
    write_fasta(normalized_input_fasta, read_fasta(input_fasta))
    interpro_out = work_dir / "query_input.interpro_extra.tsv"
    stdout_log = work_dir / "mobidb.stdout.log"
    stderr_log = work_dir / "mobidb.stderr.log"
    parsed_main = work_dir / "derived_idrs_main.tsv"
    parsed_feature = work_dir / "derived_extra_feature_summary.tsv"
    parsed_qc = work_dir / "derived_idr_qc_summary.tsv"

    mobidb_main = Path(mobidb_bin).expanduser() if mobidb_bin else Path("/mnt/usr/xcm/Documents/IDR/MobiDB-lite/src/mobidb_lite/__main__.py")
    parser_script = Path(__file__).resolve().with_name("parse_mobidblite_interpro_main.py")
    tmp_dir = work_dir / "tmp"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    python_exe = sys.executable

    mobidb_cmd = [
        str(mobidb_main),
        str(normalized_input_fasta),
        str(interpro_out),
        "--format",
        "interpro",
        "--extra",
        "--threads",
        str(mobidb_threads),
        "--tempdir",
        str(tmp_dir),
    ]
    if mobidb_main.suffix == ".py":
        mobidb_cmd = [python_exe, str(mobidb_main)] + mobidb_cmd[1:]

    with stdout_log.open("w") as stdout_handle, stderr_log.open("w") as stderr_handle:
        subprocess.run(
            mobidb_cmd,
            check=True,
            stdin=subprocess.DEVNULL,
            stdout=stdout_handle,
            stderr=stderr_handle,
        )

    subprocess.run(
        [
            python_exe,
            str(parser_script),
            "--input",
            str(interpro_out),
            "--fasta",
            str(normalized_input_fasta),
            "--panel-id",
            "query_input",
            "--display-name",
            "query_input",
            "--scientific-label",
            "query_input",
            "--source-db",
            "user_input_protein_fasta",
            "--source-release",
            "NA",
            "--output-main",
            str(parsed_main),
            "--output-feature-summary",
            str(parsed_feature),
            "--output-qc",
            str(parsed_qc),
        ],
        check=True,
        stdin=subprocess.DEVNULL,
    )

    df = pd.read_csv(parsed_main, sep="\t")
    df["sequence"] = df["sequence"].astype(str).str.upper()
    clean_df = df[df["has_bad_residue"].astype(str).eq("no")].copy().reset_index(drop=True)
    clean_df.to_csv(work_dir / "derived_idrs_clean.tsv", sep="\t", index=False)
    fasta_rows = [(row["idr_id"], row["sequence"]) for _, row in clean_df.iterrows()]
    clean_fasta = work_dir / "derived_idrs_clean.fasta"
    write_fasta(clean_fasta, fasta_rows)
    return clean_df, clean_fasta


def load_query_idrs_from_idr_fasta(input_fasta: Path, bad_residues: set[str], output_dir: Path) -> tuple[pd.DataFrame, Path]:
    rows = []
    rejected = []
    for idx, (seq_id, seq) in enumerate(read_fasta(input_fasta), start=1):
        has_bad = any(residue in bad_residues for residue in seq)
        record = {
            "protein_id": seq_id,
            "idr_id": seq_id,
            "query_order": idx,
            "length": len(seq),
            "sequence": seq,
            "has_bad_residue": "yes" if has_bad else "no",
        }
        if has_bad:
            rejected.append(record)
        else:
            rows.append(record)

    query_dir = output_dir / "input_idrs"
    query_dir.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows)
    rejected_df = pd.DataFrame(rejected)
    df.to_csv(query_dir / "input_idrs_clean.tsv", sep="\t", index=False)
    rejected_df.to_csv(query_dir / "input_idrs_rejected_bad_residue.tsv", sep="\t", index=False)
    clean_fasta = query_dir / "input_idrs_clean.fasta"
    write_fasta(clean_fasta, [(row["idr_id"], row["sequence"]) for _, row in df.iterrows()])
    return df, clean_fasta


def raw_confidence_label(combined_confidence: float, ood_flag: bool, edge_flag: bool) -> str:
    if ood_flag:
        return "ood"
    if combined_confidence >= 0.75 and not edge_flag:
        return "high"
    if combined_confidence >= 0.50:
        return "medium"
    if combined_confidence >= 0.25:
        return "low"
    return "very_low"


def calibrated_cluster_label(support_probability: float, ood_flag: bool, edge_flag: bool) -> str:
    if ood_flag:
        return "ood"
    if support_probability >= CLUSTER_PROB_HIGH_MIN and not edge_flag:
        return "high"
    if support_probability >= CLUSTER_PROB_MEDIUM_MIN:
        return "medium"
    if support_probability >= CLUSTER_PROB_LOW_MIN:
        return "low"
    return "very_low"


def weak_percentile_from_sorted(sorted_values: np.ndarray, value: float) -> float:
    if len(sorted_values) == 0:
        return 0.0
    return float(np.searchsorted(sorted_values, value, side="right") / len(sorted_values))


def scaled_low_is_good(value: float, q_low: float, q_high: float) -> float:
    if q_high <= q_low:
        return 1.0 if value <= q_low else 0.0
    return float(np.clip((q_high - value) / (q_high - q_low), 0.0, 1.0))


def scaled_high_is_good(value: float, q_low: float, q_high: float) -> float:
    if q_high <= q_low:
        return 1.0 if value >= q_high else 0.0
    return float(np.clip((value - q_low) / (q_high - q_low), 0.0, 1.0))


def validate_unique_query_ids(df: pd.DataFrame, id_col: str, *, context: str) -> None:
    dup = df[id_col].astype(str)
    duplicated = dup[dup.duplicated(keep=False)]
    if duplicated.empty:
        return
    examples = sorted(duplicated.unique().tolist())[:10]
    raise ValueError(
        f"Duplicate query IDs detected in {context}: {examples}. "
        "Stage09 requires unique query IDs to avoid result-table collisions."
    )


def load_cluster_score_calibrator(reference_dir: Path) -> dict[str, object] | None:
    path = reference_dir / "cluster_score_calibrator_isotonic.tsv"
    if not path.exists() or path.stat().st_size == 0:
        return None
    df = pd.read_csv(path, sep="\t")
    required = {"raw_score", "calibrated_probability"}
    if df.empty or not required.issubset(df.columns):
        return None
    df = df.sort_values("raw_score").drop_duplicates("raw_score", keep="last").reset_index(drop=True)
    return {
        "path": str(path),
        "raw_score": df["raw_score"].to_numpy(dtype=float),
        "calibrated_probability": df["calibrated_probability"].to_numpy(dtype=float),
    }


def apply_cluster_score_calibrator(raw_scores: pd.Series, calibrator: dict[str, object] | None) -> np.ndarray:
    values = pd.to_numeric(raw_scores, errors="coerce").fillna(0.0).to_numpy(dtype=float)
    if calibrator is None:
        return values
    xs = np.asarray(calibrator["raw_score"], dtype=float)
    ys = np.asarray(calibrator["calibrated_probability"], dtype=float)
    if len(xs) == 0:
        return values
    if len(xs) == 1:
        return np.repeat(float(ys[0]), len(values))
    return np.interp(values, xs, ys, left=float(ys[0]), right=float(ys[-1]))


def load_cluster_function_reranker(reference_dir: Path) -> dict[str, object] | None:
    path = reference_dir / CLUSTER_FUNCTION_RERANKER_MODEL_FILENAME
    if not path.exists() or path.stat().st_size == 0:
        return None
    df = pd.read_csv(path, sep="\t")
    required = {"feature", "impute_median", "scaler_mean", "scaler_scale", "coefficient", "intercept"}
    if df.empty or not required.issubset(df.columns):
        raise ValueError(f"Invalid cluster function reranker model: {path}")
    features = df["feature"].astype(str).tolist()
    missing = sorted(set(CLUSTER_FUNCTION_RERANKER_FEATURE_COLUMNS) - set(features))
    if missing:
        raise ValueError(f"Cluster function reranker model is missing features: {missing}")
    df = df.set_index("feature").loc[CLUSTER_FUNCTION_RERANKER_FEATURE_COLUMNS].reset_index()
    return {
        "path": str(path),
        "model_name": str(df["model_name"].iloc[0]) if "model_name" in df.columns else "stage09_cluster_function_logistic_numeric",
        "model_version": str(df["model_version"].iloc[0]) if "model_version" in df.columns else "unknown",
        "features": df["feature"].astype(str).tolist(),
        "impute_median": pd.to_numeric(df["impute_median"], errors="raise").to_numpy(dtype=float),
        "scaler_mean": pd.to_numeric(df["scaler_mean"], errors="raise").to_numpy(dtype=float),
        "scaler_scale": pd.to_numeric(df["scaler_scale"], errors="raise").replace(0, 1.0).to_numpy(dtype=float),
        "coefficient": pd.to_numeric(df["coefficient"], errors="raise").to_numpy(dtype=float),
        "intercept": float(pd.to_numeric(df["intercept"], errors="raise").iloc[0]),
    }


def apply_cluster_function_reranker(df: pd.DataFrame, model: dict[str, object] | None) -> pd.DataFrame:
    out = df.copy()
    if model is None:
        return out
    matrix_cols = []
    for feature in model["features"]:
        if feature in out.columns:
            values = pd.to_numeric(out[feature], errors="coerce")
        else:
            values = pd.Series(np.nan, index=out.index, dtype=float)
        matrix_cols.append(values.to_numpy(dtype=float))
    x = np.column_stack(matrix_cols)
    med = np.asarray(model["impute_median"], dtype=float)
    means = np.asarray(model["scaler_mean"], dtype=float)
    scales = np.asarray(model["scaler_scale"], dtype=float)
    coef = np.asarray(model["coefficient"], dtype=float)
    nan_mask = np.isnan(x)
    if nan_mask.any():
        x[nan_mask] = np.take(med, np.where(nan_mask)[1])
    z = (x - means) / scales
    logits = z @ coef + float(model["intercept"])
    scores = 1.0 / (1.0 + np.exp(-np.clip(logits, -709, 709)))
    out["cluster_function_rerank_score"] = scores
    out["cluster_function_reranker_model"] = str(model["model_version"])
    return out


def format_function_term(row: pd.Series, source: str) -> str:
    term_id = str(row.get("ID", "")).strip()
    description = str(row.get("Description", "")).strip()
    if source == "KEGG" and " - " in description:
        description = description.rsplit(" - ", 1)[0].strip()
    if term_id and term_id != "nan":
        return f"{description} [{term_id}]" if description else term_id
    return description if description else pd.NA


def empty_function_entry() -> dict[str, object]:
    return {
        "go_bp_terms": pd.NA,
        "go_bp_term_n": 0,
        "go_mf_terms": pd.NA,
        "go_mf_term_n": 0,
        "go_cc_terms": pd.NA,
        "go_cc_term_n": 0,
        "kegg_terms": pd.NA,
        "kegg_term_n": 0,
    }


def resolve_reference_manifest_path(reference_dir: Path, value: object) -> Path:
    path = Path(str(value)).expanduser()
    return path if path.is_absolute() else reference_dir / path


def load_cluster_function_lookup(
    manifest_df: pd.DataFrame,
    reference_dir: Path,
) -> dict[tuple[str, str], dict[str, object]]:
    lookup: dict[tuple[str, str], dict[str, object]] = {}
    for _, manifest_row in manifest_df.iterrows():
        species = str(manifest_row["species"])
        stage7_dir = resolve_reference_manifest_path(reference_dir, manifest_row["stage7_dir"])
        for source, (filename, terms_col, count_col) in FUNCTION_SOURCES.items():
            path = stage7_dir / filename
            if not path.exists():
                continue
            try:
                df = pd.read_csv(path, sep="\t")
            except pd.errors.EmptyDataError:
                continue
            if df.empty or "cluster_label" not in df.columns:
                continue
            if "p.adjust" in df.columns:
                df["p.adjust"] = pd.to_numeric(df["p.adjust"], errors="coerce")
                df = df[df["p.adjust"].le(0.05)].copy()
            if df.empty:
                continue
            sort_cols = [col for col in ["cluster_label", "p.adjust", "pvalue"] if col in df.columns]
            ascending = [True] * len(sort_cols)
            if "FoldEnrichment" in df.columns:
                df["FoldEnrichment"] = pd.to_numeric(df["FoldEnrichment"], errors="coerce")
                sort_cols.append("FoldEnrichment")
                ascending.append(False)
            if "Count" in df.columns:
                df["Count"] = pd.to_numeric(df["Count"], errors="coerce")
                sort_cols.append("Count")
                ascending.append(False)
            ranked = df.sort_values(sort_cols, ascending=ascending, na_position="last")
            for cluster_label, subdf in ranked.groupby("cluster_label", sort=False):
                entry = lookup.setdefault(
                    (species, str(cluster_label)),
                    empty_function_entry(),
                )
                terms = [
                    str(term)
                    for term in subdf.apply(lambda row: format_function_term(row, source), axis=1).tolist()
                    if pd.notna(term) and str(term)
                ]
                entry[terms_col] = "; ".join(terms) if terms else pd.NA
                entry[count_col] = int(len(terms))
    return lookup


def load_pifc_function_lookup(reference_dir: Path, project_root: Path) -> dict[str, dict[str, object]]:
    candidates = [
        reference_dir / "pifc_function_summary.tsv",
        project_root
        / "result"
        / "species"
        / "stage8_pan"
        / "graph_community"
        / "pifc_evidence_2026-04-21_keggbase_ties_v1"
        / "pifc_function_summary.tsv",
    ]
    summary_path = next((path for path in candidates if path.exists()), None)
    if summary_path is None:
        return {}
    df = pd.read_csv(summary_path, sep="\t")
    lookup: dict[str, dict[str, object]] = {}
    for _, row in df.iterrows():
        lookup[str(row["pifc_id"])] = {
            "pifc_evidence_tier": row.get("evidence_tier", pd.NA),
            "pifc_function_theme": row.get("functional_theme_summary", pd.NA),
            "pifc_go_summary": row.get("convergent_go_terms", pd.NA),
            "pifc_kegg_top_term": row.get("kegg_top_term", pd.NA),
        }
    return lookup


def add_cluster_function_columns(
    df: pd.DataFrame,
    cluster_function_lookup: dict[tuple[str, str], dict[str, object]],
) -> pd.DataFrame:
    out = df.copy()
    for col in [
        "go_bp_terms",
        "go_bp_term_n",
        "go_mf_terms",
        "go_mf_term_n",
        "go_cc_terms",
        "go_cc_term_n",
        "kegg_terms",
        "kegg_term_n",
    ]:
        out[col] = [
            cluster_function_lookup.get((str(species), str(cluster)), {}).get(col, pd.NA)
            for species, cluster in zip(out["species"], out["nearest_cluster_label"])
        ]
    return out


def add_pifc_function_columns(
    df: pd.DataFrame,
    pifc_function_lookup: dict[str, dict[str, object]],
) -> pd.DataFrame:
    out = df.copy()
    for col in ["pifc_evidence_tier", "pifc_function_theme", "pifc_go_summary", "pifc_kegg_top_term"]:
        out[col] = [
            pifc_function_lookup.get(str(pifc_id), {}).get(col, pd.NA)
            for pifc_id in out.get("pifc_id", pd.Series(dtype=object))
        ]
    return out


def finalize_cluster_confidence_columns(
    df: pd.DataFrame,
    calibrator: dict[str, object] | None,
) -> pd.DataFrame:
    out = df.copy()
    out["raw_combined_confidence"] = pd.to_numeric(out["combined_confidence"], errors="coerce")
    out["cluster_support_probability"] = apply_cluster_score_calibrator(out["raw_combined_confidence"], calibrator)
    out["confidence_score"] = pd.Series(out["cluster_support_probability"], index=out.index).round(3)
    if calibrator is None:
        out["confidence_label"] = [
            raw_confidence_label(float(score), bool(ood_flag), bool(edge_flag))
            for score, ood_flag, edge_flag in zip(
                out["raw_combined_confidence"].fillna(0.0),
                out["ood_flag"].astype(bool),
                out["edge_of_support_flag"].astype(bool),
            )
        ]
    else:
        out["confidence_label"] = [
            calibrated_cluster_label(float(score), bool(ood_flag), bool(edge_flag))
            for score, ood_flag, edge_flag in zip(
                out["cluster_support_probability"],
                out["ood_flag"].astype(bool),
                out["edge_of_support_flag"].astype(bool),
            )
        ]
    return out


def resolve_cluster_scope_species(args: argparse.Namespace, manifest_df: pd.DataFrame) -> list[str]:
    available = manifest_df["species"].astype(str).tolist()
    available_set = set(available)
    if args.cluster_scope == "global":
        return available
    raw_selected = str(args.selected_species).replace(";", ",")
    selected = []
    seen = set()
    for item in [part.strip() for part in raw_selected.split(",") if part.strip()]:
        if item not in seen:
            selected.append(item)
            seen.add(item)
    if not selected:
        raise ValueError("--selected-species is required when --cluster-scope selected_species")
    unknown = sorted(set(selected) - available_set)
    if unknown:
        raise ValueError(f"Unknown --selected-species entries: {unknown}. Available species: {available}")
    return selected


def prediction_sort_key_columns(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["_ood_sort"] = out["ood_flag"].astype(bool).astype(int)
    out["_edge_sort"] = out["edge_of_support_flag"].astype(bool).astype(int)
    if "cluster_function_rerank_score" in out.columns:
        out["_function_rerank_sort"] = pd.to_numeric(out["cluster_function_rerank_score"], errors="coerce")
    else:
        out["_function_rerank_sort"] = np.nan
    if "cluster_support_probability" in out.columns:
        out["_cluster_support_sort"] = pd.to_numeric(out["cluster_support_probability"], errors="coerce")
    else:
        out["_cluster_support_sort"] = np.nan
    out["_confidence_sort"] = pd.to_numeric(out["combined_confidence"], errors="coerce")
    out["_dmin_sort"] = pd.to_numeric(out["d_min"], errors="coerce")
    out["_distance_sort"] = pd.to_numeric(out["nearest_centroid_sqdist"], errors="coerce")
    return out


def select_global_topk_rows(df: pd.DataFrame, top_k: int = TOP_K_GLOBAL) -> pd.DataFrame:
    candidates = prediction_sort_key_columns(df)
    if "cluster_function_rerank_score" in df.columns:
        ranked = candidates.sort_values(
            [
                "query_id",
                "_ood_sort",
                "_edge_sort",
                "_function_rerank_sort",
                "_cluster_support_sort",
                "_confidence_sort",
                "_dmin_sort",
                "_distance_sort",
                "species",
                "nearest_cluster_label",
            ],
            ascending=[True, True, True, False, False, False, False, True, True, True],
            na_position="last",
        )
    else:
        ranked = candidates.sort_values(
            ["query_id", "_ood_sort", "_edge_sort", "_confidence_sort", "_dmin_sort", "_distance_sort", "species", "nearest_cluster_label"],
            ascending=[True, True, True, False, False, True, True, True],
            na_position="last",
        )
    out = ranked.groupby("query_id", sort=False).head(top_k).copy()
    out["prediction_rank"] = out.groupby("query_id").cumcount() + 1
    out["prediction_scope"] = "global"
    return out.drop(
        columns=[
            "_ood_sort",
            "_edge_sort",
            "_function_rerank_sort",
            "_cluster_support_sort",
            "_confidence_sort",
            "_dmin_sort",
            "_distance_sort",
        ],
        errors="ignore",
    )


def build_user_cluster_predictions(
    global_top3_df: pd.DataFrame,
    per_species_top3_df: pd.DataFrame,
    *,
    cluster_scope: str,
    selected_species: list[str],
) -> pd.DataFrame:
    if cluster_scope == "global":
        user_df = global_top3_df.copy()
    else:
        candidates = per_species_top3_df[per_species_top3_df["species"].astype(str).isin(selected_species)].copy()
        if "cluster_function_rerank_score" in candidates.columns:
            ranked = prediction_sort_key_columns(candidates).sort_values(
                [
                    "query_id",
                    "species",
                    "_ood_sort",
                    "_edge_sort",
                    "_function_rerank_sort",
                    "_cluster_support_sort",
                    "_confidence_sort",
                    "_dmin_sort",
                    "_distance_sort",
                    "nearest_cluster_label",
                ],
                ascending=[True, True, True, True, False, False, False, False, True, True],
                na_position="last",
            )
            user_df = ranked.drop(
                columns=[
                    "_ood_sort",
                    "_edge_sort",
                    "_function_rerank_sort",
                    "_cluster_support_sort",
                    "_confidence_sort",
                    "_dmin_sort",
                    "_distance_sort",
                ],
                errors="ignore",
            ).copy()
            user_df["prediction_rank"] = user_df.groupby(["query_id", "species"]).cumcount() + 1
        else:
            user_df = candidates.sort_values(["query_id", "species", "cluster_rank_within_species"]).copy()
            user_df["prediction_rank"] = user_df["cluster_rank_within_species"].astype(int)
        user_df["prediction_scope"] = "selected_species"

    if "confidence_score" not in user_df.columns:
        user_df["confidence_score"] = pd.to_numeric(user_df["combined_confidence"], errors="coerce").round(3)
    user_df["distance"] = pd.to_numeric(user_df["nearest_centroid_sqdist"], errors="coerce").round(3)
    user_df["margin_d_min"] = pd.to_numeric(user_df["d_min"], errors="coerce").round(3)
    user_df["ood_status"] = np.where(
        user_df["ood_flag"].astype(bool),
        "out_of_distribution",
        np.where(user_df["edge_of_support_flag"].astype(bool), "edge_of_support", "in_distribution"),
    )
    user_df["cluster_confidence_score"] = user_df["confidence_score"]
    user_df["cluster_confidence_label"] = user_df["confidence_label"]
    user_df["cluster_distance"] = user_df["distance"]
    user_df["cluster_margin_d_min"] = user_df["margin_d_min"]
    columns = [
        "query_id",
        "query_length",
        "prediction_scope",
        "prediction_rank",
        "species",
        "scientific_name",
        "chinese_name",
        "nearest_cluster_label",
        "raw_combined_confidence",
        "cluster_support_probability",
        "confidence_score",
        "confidence_label",
        "cluster_confidence_score",
        "cluster_confidence_label",
        "cluster_function_rerank_score",
        "cluster_function_reranker_model",
        "distance",
        "margin_d_min",
        "cluster_distance",
        "cluster_margin_d_min",
        "ood_status",
        "go_bp_term_n",
        "go_bp_terms",
        "go_mf_term_n",
        "go_mf_terms",
        "go_cc_term_n",
        "go_cc_terms",
        "kegg_term_n",
        "kegg_terms",
        "pifc_member_hit",
    ]
    existing_columns = [col for col in columns if col in user_df.columns]
    return user_df[existing_columns].reset_index(drop=True)


def build_user_summary(
    user_cluster_df: pd.DataFrame,
    pifc_call_df: pd.DataFrame,
    pifc_candidate_df: pd.DataFrame,
    *,
    cluster_scope: str,
    selected_species: list[str],
) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    call_lookup = (
        pifc_call_df.sort_values(["query_id", "combined_confidence", "pifc_id"], ascending=[True, False, True])
        .drop_duplicates("query_id", keep="first")
        .set_index("query_id")
        .to_dict(orient="index")
        if not pifc_call_df.empty
        else {}
    )
    candidate_lookup = (
        pifc_candidate_df.sort_values(["query_id", "combined_confidence", "pifc_id"], ascending=[True, False, True])
        .drop_duplicates("query_id", keep="first")
        .set_index("query_id")
        .to_dict(orient="index")
        if not pifc_candidate_df.empty
        else {}
    )

    for query_id, subdf in user_cluster_df.groupby("query_id", sort=False):
        ordered = subdf.sort_values(["prediction_rank", "species", "nearest_cluster_label"], ascending=[True, True, True]).copy()
        cluster_hits = [
            f"{row.species}|{row.nearest_cluster_label}:{row.confidence_label}/{row.confidence_score}"
            for row in ordered.itertuples(index=False)
        ]
        best_row = ordered.sort_values(
            ["confidence_score", "margin_d_min", "distance", "species", "nearest_cluster_label"],
            ascending=[False, False, True, True, True],
        ).iloc[0]
        call = call_lookup.get(str(query_id))
        candidate = candidate_lookup.get(str(query_id))
        pifc_source = call if call is not None else candidate
        rows.append(
            {
                "query_id": query_id,
                "query_length": int(ordered.iloc[0]["query_length"]),
                "cluster_scope": cluster_scope,
                "selected_species": ",".join(selected_species) if cluster_scope == "selected_species" else "ALL_REFERENCE_SPECIES",
                "cluster_top_hits": "; ".join(cluster_hits),
                "best_cluster_species": best_row["species"],
                "best_cluster_label": best_row["nearest_cluster_label"],
                "best_cluster_confidence_score": round(float(best_row["confidence_score"]), 3),
                "best_cluster_confidence_label": best_row["confidence_label"],
                "best_cluster_margin_d_min": round(float(best_row["margin_d_min"]), 3),
                "best_cluster_distance": round(float(best_row["distance"]), 3),
                "best_cluster_ood_status": best_row["ood_status"],
                "best_cluster_hit": (
                    f"{best_row['species']}|{best_row['nearest_cluster_label']}:{best_row['confidence_label']}/{best_row['confidence_score']}"
                    if cluster_hits
                    else pd.NA
                ),
                "pifc_call": call["pifc_id"] if call is not None else pd.NA,
                "pifc_call_confidence": round(float(call["combined_confidence"]), 3) if call is not None else pd.NA,
                "pifc_call_label": call["confidence_label"] if call is not None else pd.NA,
                "top_pifc_candidate": candidate["pifc_id"] if candidate is not None else pd.NA,
                "top_pifc_candidate_confidence": round(float(candidate["combined_confidence"]), 3) if candidate is not None else pd.NA,
                "top_pifc_candidate_score": round(float(candidate["combined_confidence"]), 3) if candidate is not None else pd.NA,
                "top_pifc_candidate_label": candidate["confidence_label"] if candidate is not None else pd.NA,
                "pifc_function_theme": pifc_source.get("pifc_function_theme", pd.NA) if pifc_source is not None else pd.NA,
                "pifc_go_summary": pifc_source.get("pifc_go_summary", pd.NA) if pifc_source is not None else pd.NA,
                "pifc_kegg_top_term": pifc_source.get("pifc_kegg_top_term", pd.NA) if pifc_source is not None else pd.NA,
            }
        )
    return pd.DataFrame(rows)


def better_species_call(candidate: dict[str, object], incumbent: dict[str, object] | None) -> bool:
    if incumbent is None:
        return True
    cand_key = (
        float(candidate["combined_confidence"]),
        float(candidate["d_min"]),
        -float(candidate["nearest_centroid_sqdist"]),
    )
    inc_key = (
        float(incumbent["combined_confidence"]),
        float(incumbent["d_min"]),
        -float(incumbent["nearest_centroid_sqdist"]),
    )
    return cand_key > inc_key


def better_pifc_support(candidate: dict[str, object], incumbent: dict[str, object] | None) -> bool:
    if incumbent is None:
        return True
    cand_key = (
        float(candidate["combined_confidence"]),
        float(candidate["family_combined_confidence"]),
        float(candidate["member_combined_confidence"]),
        float(candidate["d_min"]),
        -float(candidate["family_nearest_sqdist"]),
    )
    inc_key = (
        float(incumbent["combined_confidence"]),
        float(incumbent["family_combined_confidence"]),
        float(incumbent["member_combined_confidence"]),
        float(incumbent["d_min"]),
        -float(incumbent["family_nearest_sqdist"]),
    )
    return cand_key > inc_key


def stable_sigmoid(value: float) -> float:
    if value >= 0:
        z = np.exp(-value)
        return float(1.0 / (1.0 + z))
    z = np.exp(value)
    return float(z / (1.0 + z))


def bool_like(value: object) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    text = str(value).strip().lower()
    if text in {"", "nan", "na", "none", "null", "false", "0", "no"}:
        return False
    if text in {"true", "1", "yes"}:
        return True
    return bool(value)


def load_pifc_logistic_model(reference_dir: Path) -> dict[str, dict[str, object]]:
    model_path = reference_dir / PIFC_LOGISTIC_MODEL_FILENAME
    if not model_path.exists():
        raise FileNotFoundError(
            f"Missing required pIFC Logistic model artifact: {model_path}. "
            "Rebuild or sync the stage09 reference bundle before running predictor v3."
        )
    model_df = pd.read_csv(model_path, sep="\t")
    required_columns = {
        "pifc_id",
        "fit_status",
        "raw_intercept",
        *[f"raw_coef_{feature}" for feature in PIFC_LOGISTIC_FEATURE_COLUMNS],
    }
    missing = sorted(required_columns.difference(model_df.columns))
    if missing:
        raise ValueError(f"pIFC Logistic model artifact is missing columns: {missing}")
    model_lookup: dict[str, dict[str, object]] = {}
    for _, row in model_df.iterrows():
        if str(row["fit_status"]) != "ok":
            raise ValueError(f"pIFC Logistic model for {row['pifc_id']} is not fitted: {row['fit_status']}")
        pifc_id = str(row["pifc_id"])
        model_lookup[pifc_id] = {
            "raw_intercept": float(row["raw_intercept"]),
            "raw_coef": {
                feature: float(row[f"raw_coef_{feature}"])
                for feature in PIFC_LOGISTIC_FEATURE_COLUMNS
            },
        }
    return model_lookup


def score_pifc_logistic(pifc_id: str, features: dict[str, float], model_lookup: dict[str, dict[str, object]]) -> float:
    model = model_lookup[pifc_id]
    logit = float(model["raw_intercept"])
    coefficients = model["raw_coef"]
    for feature in PIFC_LOGISTIC_FEATURE_COLUMNS:
        logit += float(coefficients[feature]) * float(features.get(feature, 0.0))
    return stable_sigmoid(logit)


def load_pifc_acceptance_model(reference_dir: Path) -> dict[str, object] | None:
    model_path = reference_dir / PIFC_ACCEPTANCE_MODEL_FILENAME
    if not model_path.exists():
        return None
    model_df = pd.read_csv(model_path, sep="\t")
    if model_df.empty:
        raise ValueError(f"pIFC acceptance model artifact is empty: {model_path}")
    row = model_df.iloc[0]
    required_columns = {
        "model_name",
        "raw_intercept",
        "top1_only_threshold",
        "multi_call_threshold",
        *[f"raw_coef_{feature}" for feature in PIFC_ACCEPTANCE_FEATURE_COLUMNS],
    }
    missing = sorted(required_columns.difference(model_df.columns))
    if missing:
        raise ValueError(f"pIFC acceptance model artifact is missing columns: {missing}")
    return {
        "path": str(model_path),
        "model_name": str(row["model_name"]),
        "model_type": str(row.get("model_type", "")),
        "feature_columns": list(PIFC_ACCEPTANCE_FEATURE_COLUMNS),
        "raw_intercept": float(row["raw_intercept"]),
        "raw_coef": {
            feature: float(row[f"raw_coef_{feature}"])
            for feature in PIFC_ACCEPTANCE_FEATURE_COLUMNS
        },
        "threshold_lookup": {
            "top1_only": float(row["top1_only_threshold"]),
            "multi_call": float(row["multi_call_threshold"]),
        },
        "decision_mode": PIFC_ACCEPTANCE_DEFAULT_DECISION_MODE,
    }


def score_pifc_acceptance(features: dict[str, float], model: dict[str, object] | None) -> float:
    if model is None:
        return float(features.get("pifc_logistic_score", 0.0))
    logit = float(model["raw_intercept"])
    coefficients = model["raw_coef"]
    for feature in PIFC_ACCEPTANCE_FEATURE_COLUMNS:
        logit += float(coefficients[feature]) * float(features.get(feature, 0.0))
    return stable_sigmoid(logit)


def load_reference(
    reference_dir: Path,
) -> tuple[
    pd.DataFrame,
    dict[tuple[str, str], dict],
    pd.DataFrame,
    dict[str, dict[str, object]],
    dict[str, dict[str, object]],
    dict[str, object] | None,
]:
    manifest = pd.read_csv(reference_dir / "stage09_reference_manifest.tsv", sep="\t")
    pifc_map = pd.read_csv(reference_dir / "pifc_member_clusters.tsv", sep="\t")
    calibration = pd.read_csv(reference_dir / "cluster_calibration_quantiles.tsv", sep="\t")
    calibration_lookup = {
        (row["species"], row["cluster_label"]): row
        for _, row in calibration.iterrows()
    }
    family_centroids = pd.read_csv(reference_dir / "pifc_family_centroids.tsv", sep="\t")
    family_calibration = pd.read_csv(reference_dir / "pifc_family_calibration.tsv", sep="\t")
    family_member_distances = pd.read_csv(reference_dir / "pifc_family_member_distances.tsv", sep="\t")
    feature_cols = [
        col
        for col in family_centroids.columns
        if col not in {"pifc_id", "member_species_n", "member_clade_n", "reference_centroid_policy"}
    ]
    family_lookup: dict[str, dict[str, object]] = {}
    for _, row in family_centroids.iterrows():
        pifc_id = str(row["pifc_id"])
        cal_row = family_calibration[family_calibration["pifc_id"].astype(str).eq(pifc_id)].iloc[0].to_dict()
        dist_df = family_member_distances[family_member_distances["pifc_id"].astype(str).eq(pifc_id)]
        family_lookup[pifc_id] = {
            "centroid_vector": row[feature_cols].to_numpy(dtype=float),
            "member_species_n": int(row["member_species_n"]),
            "member_clade_n": int(row["member_clade_n"]),
            "calibration": cal_row,
            "sorted_sqdist": np.sort(dist_df["member_sqdist_to_family_centroid"].to_numpy(dtype=float)),
            "sorted_cosine": np.sort(dist_df["member_cosine_to_family_centroid"].to_numpy(dtype=float)),
        }
    pifc_logistic_model = load_pifc_logistic_model(reference_dir)
    pifc_acceptance_model = load_pifc_acceptance_model(reference_dir)
    return manifest, calibration_lookup, pifc_map, family_lookup, pifc_logistic_model, pifc_acceptance_model


def load_species_cache(
    manifest_df: pd.DataFrame,
    feature_cols: list[str],
    compositional_features: list[str],
    reference_dir: Path,
) -> dict[str, dict[str, object]]:
    cache: dict[str, dict[str, object]] = {}
    for _, row in manifest_df.iterrows():
        species = row["species"]
        centroid_path = resolve_reference_manifest_path(reference_dir, row["centroid_path"])
        prior_path = resolve_reference_manifest_path(reference_dir, row["prior_path"])
        centroids = pd.read_csv(centroid_path, sep="\t").copy()
        centroids["cluster_label"] = centroids["cluster"].map(lambda value: f"Cluster_{int(value):02d}")
        prior_df = pd.read_csv(prior_path, sep="\t")
        mean_map = dict(zip(prior_df["Feature"], prior_df["Mean"]))
        std_map = dict(zip(prior_df["Feature"], prior_df["Std"]))
        prior_mean_vec = np.array([mean_map[feature] for feature in compositional_features], dtype=float)
        prior_std_vec = np.array([std_map[feature] for feature in compositional_features], dtype=float)
        raw_path = reference_dir / "calibration_raw" / f"{species}_assignment_calibration.tsv.gz"
        raw_df = pd.read_csv(raw_path, sep="\t")
        cluster_arrays = {}
        for cluster_label, subdf in raw_df.groupby("cluster_label"):
            cluster_arrays[cluster_label] = {
                "nearest_sqdist": np.sort(subdf["nearest_centroid_sqdist"].to_numpy(dtype=float)),
                "d_min": np.sort(subdf["d_min"].to_numpy(dtype=float)),
            }
        cache[species] = {
            "metadata": row.to_dict(),
            "centroids": centroids,
            "feature_cols": feature_cols,
            "centroid_matrix": centroids[feature_cols].to_numpy(dtype=float),
            "cluster_labels": centroids["cluster_label"].astype(str).to_numpy(),
            "cluster_index_lookup": {
                str(cluster_label): int(idx)
                for idx, cluster_label in enumerate(centroids["cluster_label"].astype(str).tolist())
            },
            "prior_mean_vec": prior_mean_vec,
            "prior_std_vec": prior_std_vec,
            "cluster_arrays": cluster_arrays,
        }
    return cache


def build_runtime_state(project_root: Path, reference_dir: Path) -> dict[str, object]:
    core = load_nardini_core(project_root)
    all_features = core["ALL_FEATURES"]
    compositional_features = core["COMPOSITIONAL_FEATURES"]
    manifest_df, calibration_lookup, pifc_map, family_lookup, pifc_logistic_model, pifc_acceptance_model = load_reference(reference_dir)
    species_cache = load_species_cache(manifest_df, all_features, compositional_features, reference_dir)
    manifest_records = manifest_df.to_dict("records")
    species_to_clade = {
        str(row["species"]): str(row["broad_clade"])
        for _, row in manifest_df.iterrows()
    }
    pifc_member_lookup = {
        (str(row["species"]), str(row["species_cluster_label"]).split("|", 1)[1]): str(row["pifc_id"])
        for _, row in pifc_map.iterrows()
    }
    return {
        "project_root": project_root,
        "reference_dir": reference_dir,
        "manifest_df": manifest_df,
        "manifest_records": manifest_records,
        "species_cache": species_cache,
        "calibration_lookup": calibration_lookup,
        "pifc_map": pifc_map,
        "pifc_member_lookup": pifc_member_lookup,
        "family_lookup": family_lookup,
        "pifc_logistic_model": pifc_logistic_model,
        "pifc_acceptance_model": pifc_acceptance_model,
        "species_to_clade": species_to_clade,
        **core,
    }


def init_worker(project_root_str: str, reference_dir_str: str, num_scrambles: int, audit_level: str) -> None:
    project_root = Path(project_root_str)
    reference_dir = Path(reference_dir_str)
    already_loaded = (
        _WORKER_STATE.get("project_root") == project_root
        and _WORKER_STATE.get("reference_dir") == reference_dir
        and "species_cache" in _WORKER_STATE
    )
    if not already_loaded:
        _WORKER_STATE.clear()
        _WORKER_STATE.update(build_runtime_state(project_root, reference_dir))

    _WORKER_STATE["num_scrambles"] = int(num_scrambles)
    _WORKER_STATE["audit_level"] = str(audit_level)


def build_species_cluster_call(
    *,
    query_id: str,
    query_length: int,
    species_row: pd.Series,
    cached: dict[str, object],
    calibration_lookup: dict[tuple[str, str], dict],
    pifc_member_lookup: dict[tuple[str, str], str],
    dist_vec: np.ndarray,
    cluster_idx: int,
    cluster_rank: int,
    next_idx: int,
) -> dict[str, object]:
    species = str(species_row["species"])
    nearest_cluster_label = str(cached["cluster_labels"][cluster_idx])
    nearest_sqdist = float(dist_vec[cluster_idx])
    next_sqdist = float(dist_vec[next_idx])
    d_min = float(next_sqdist - nearest_sqdist)

    cluster_arrays = cached["cluster_arrays"][nearest_cluster_label]
    ref_dists = cluster_arrays["nearest_sqdist"]
    ref_dmins = cluster_arrays["d_min"]
    distance_percentile = weak_percentile_from_sorted(ref_dists, nearest_sqdist)
    dmin_percentile = weak_percentile_from_sorted(ref_dmins, d_min)
    distance_confidence = max(0.0, 1.0 - distance_percentile)
    dmin_confidence = max(0.0, dmin_percentile)
    combined_confidence = float(gmean([max(distance_confidence, 1e-6), max(dmin_confidence, 1e-6)]))

    cal_row = calibration_lookup[(species, nearest_cluster_label)]
    ood_distance_flag = bool(nearest_sqdist > float(cal_row["nearest_sqdist_q99"]))
    ood_gap_flag = bool(d_min < float(cal_row["d_min_q01"]))
    ood_flag = bool(ood_distance_flag and ood_gap_flag)
    edge_flag = bool(ood_distance_flag ^ ood_gap_flag)

    return {
        "query_id": query_id,
        "query_length": int(query_length),
        "species": species,
        "scientific_name": species_row["scientific_name"],
        "chinese_name": species_row["chinese_name"],
        "broad_clade": species_row["broad_clade"],
        "stage08_group": species_row["stage08_group"],
        "final_k": int(species_row["final_k"]),
        "cluster_rank_within_species": int(cluster_rank),
        "nearest_cluster_label": nearest_cluster_label,
        "nearest_centroid_sqdist": nearest_sqdist,
        "second_nearest_centroid_sqdist": next_sqdist,
        "d_min": d_min,
        "distance_percentile_within_cluster": distance_percentile,
        "d_min_percentile_within_cluster": dmin_percentile,
        "distance_confidence": distance_confidence,
        "d_min_confidence": dmin_confidence,
        "combined_confidence": combined_confidence,
        "ood_distance_flag": ood_distance_flag,
        "ood_gap_flag": ood_gap_flag,
        "ood_flag": ood_flag,
        "edge_of_support_flag": edge_flag,
        "confidence_label": raw_confidence_label(combined_confidence, ood_flag, edge_flag),
        "pifc_member_hit": pifc_member_lookup.get((species, nearest_cluster_label), pd.NA),
    }


def finalize_pifc_candidates(
    candidate_rows: list[dict[str, object]],
    acceptance_model: dict[str, object] | None,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    if not candidate_rows:
        return [], []

    staged_rows = [row.copy() for row in candidate_rows]
    staged_rows.sort(
        key=lambda row: (
            -float(row["pifc_logistic_score"]),
            -float(row["best_support_combined_confidence"]),
            str(row["pifc_id"]),
        )
    )
    query_candidate_n = float(len(staged_rows))
    best_score = float(staged_rows[0]["pifc_logistic_score"])
    for idx, row in enumerate(staged_rows, start=1):
        next_score = float(staged_rows[idx]["pifc_logistic_score"]) if idx < len(staged_rows) else 0.0
        acceptance_features = {
            "pifc_logistic_score": float(row["pifc_logistic_score"]),
            "best_support_combined_confidence": float(row["best_support_combined_confidence"]),
            "member_combined_confidence": float(row["member_combined_confidence"]),
            "family_combined_confidence": float(row["family_combined_confidence"]),
            "support_species_n_conf25": float(row["support_species_n_conf25"]),
            "support_clade_n_conf25": float(row["support_clade_n_conf25"]),
            "support_row_n": float(row["support_row_n"]),
            "ood_row_fraction": float(row["ood_row_fraction"]),
            "query_candidate_n": query_candidate_n,
            "candidate_rank_within_query": float(idx),
            "score_gap_from_best": float(best_score - float(row["pifc_logistic_score"])),
            "score_margin_to_next": float(float(row["pifc_logistic_score"]) - next_score),
            "ood_flag_numeric": float(bool_like(row["ood_flag"])),
            "member_edge_numeric": float(bool_like(row["member_edge_of_support_flag"])),
            "family_edge_numeric": float(bool_like(row["family_edge_of_support_flag"])),
        }
        acceptance_score = score_pifc_acceptance(acceptance_features, acceptance_model)
        row.update(acceptance_features)
        row["pifc_acceptance_score"] = acceptance_score
        row["combined_confidence"] = acceptance_score
        row["pifc_acceptance_threshold"] = (
            float(acceptance_model["threshold_lookup"][str(acceptance_model["decision_mode"])])
            if acceptance_model is not None
            else PIFC_LOGISTIC_CALL_CUTOFF
        )
        row["pifc_acceptance_decision_mode"] = (
            str(acceptance_model["decision_mode"])
            if acceptance_model is not None
            else "multi_call"
        )
        row["pifc_acceptance_model"] = (
            str(acceptance_model["model_name"])
            if acceptance_model is not None
            else "legacy_logistic_cutoff_only"
        )
        edge_flag = bool_like(row["member_edge_of_support_flag"]) or bool_like(row["family_edge_of_support_flag"])
        row["confidence_label"] = raw_confidence_label(float(row["combined_confidence"]), bool_like(row["ood_flag"]), edge_flag)
        row["emitted_as_call"] = False

    if acceptance_model is None:
        threshold = PIFC_LOGISTIC_CALL_CUTOFF
        for row in staged_rows:
            row["emitted_as_call"] = bool(float(row["pifc_logistic_score"]) >= threshold)
    else:
        decision_mode = str(acceptance_model["decision_mode"])
        threshold = float(acceptance_model["threshold_lookup"][decision_mode])
        ranked_rows = sorted(
            staged_rows,
            key=lambda row: (
                -float(row["pifc_acceptance_score"]),
                -float(row["pifc_logistic_score"]),
                -float(row["best_support_combined_confidence"]),
                str(row["pifc_id"]),
            )
        )
        if decision_mode == "top1_only":
            best_row = ranked_rows[0]
            best_row["emitted_as_call"] = bool(float(best_row["pifc_acceptance_score"]) >= threshold)
        elif decision_mode == "multi_call":
            for row in ranked_rows:
                row["emitted_as_call"] = bool(float(row["pifc_acceptance_score"]) >= threshold)
        else:
            raise ValueError(f"Unsupported pIFC acceptance decision mode: {decision_mode}")

    staged_rows.sort(
        key=lambda row: (
            -float(row["combined_confidence"]),
            -float(row["pifc_logistic_score"]),
            -float(row["support_species_n_conf25"]),
            -float(row["support_clade_n_conf25"]),
            str(row["pifc_id"]),
        )
    )
    call_rows = [
        {key: value for key, value in row.items() if key != "emitted_as_call"}
        for row in staged_rows
        if bool(row["emitted_as_call"])
    ]
    return staged_rows, call_rows


def build_pifc_rows(
    *,
    query_id: str,
    pifc_support: dict[str, dict[str, object]],
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    family_lookup = _WORKER_STATE["family_lookup"]
    species_cache = _WORKER_STATE["species_cache"]
    pifc_logistic_model = _WORKER_STATE["pifc_logistic_model"]
    pifc_acceptance_model = _WORKER_STATE["pifc_acceptance_model"]
    candidate_rows: list[dict[str, object]] = []

    for pifc_id in sorted(pifc_support):
        support = pifc_support[pifc_id]
        family_entry = family_lookup[pifc_id]
        best_support_row: dict[str, object] | None = None
        support_rows: list[dict[str, object]] = []
        centroid_vector = family_entry["centroid_vector"]
        sorted_sqdist = family_entry["sorted_sqdist"]
        sorted_cosine = family_entry["sorted_cosine"]
        cal_row = family_entry["calibration"]

        for member_call in support["support_calls"]:
            species = str(member_call["species"])
            cluster_label = str(member_call["nearest_cluster_label"])
            cached = species_cache[species]
            cluster_idx = int(cached["cluster_index_lookup"][cluster_label])
            cluster_vector = cached["centroid_matrix"][cluster_idx]
            sqdist = float(
                cdist(
                    cluster_vector.reshape(1, -1),
                    centroid_vector.reshape(1, -1),
                    metric="sqeuclidean",
                ).ravel()[0]
            )
            cluster_norm = float(np.linalg.norm(cluster_vector))
            centroid_norm = float(np.linalg.norm(centroid_vector))
            cosine = float((cluster_vector @ centroid_vector) / max(cluster_norm * centroid_norm, 1e-12))
            distance_percentile = weak_percentile_from_sorted(sorted_sqdist, sqdist)
            cosine_percentile = weak_percentile_from_sorted(sorted_cosine, cosine)
            distance_confidence = scaled_low_is_good(
                sqdist,
                float(cal_row["family_sqdist_q05"]),
                float(cal_row["family_sqdist_q95"]),
            )
            cosine_confidence = scaled_high_is_good(
                cosine,
                float(cal_row["family_cosine_q05"]),
                float(cal_row["family_cosine_q95"]),
            )
            family_combined_confidence = float(
                gmean([max(distance_confidence, 1e-6), max(cosine_confidence, 1e-6)])
            )
            family_ood_distance_flag = bool(sqdist > float(cal_row["family_sqdist_q99"]))
            family_ood_cosine_flag = bool(cosine < float(cal_row["family_cosine_q01"]))
            family_ood_flag = bool(family_ood_distance_flag and family_ood_cosine_flag)
            family_edge_flag = bool(family_ood_distance_flag ^ family_ood_cosine_flag)
            member_confidence = float(member_call["combined_confidence"])
            joint_confidence = float(
                gmean([max(member_confidence, 1e-6), max(family_combined_confidence, 1e-6)])
            )
            support_row = {
                "support_species": species,
                "support_cluster_label": cluster_label,
                "support_cluster_rank_within_species": int(member_call["cluster_rank_within_species"]),
                "nearest_centroid_sqdist": float(member_call["nearest_centroid_sqdist"]),
                "d_min": float(member_call["d_min"]),
                "member_combined_confidence": member_confidence,
                "member_ood_flag": bool(member_call["ood_flag"]),
                "member_edge_of_support_flag": bool(member_call["edge_of_support_flag"]),
                "family_support_species": species,
                "family_support_cluster_label": cluster_label,
                "family_nearest_sqdist": sqdist,
                "family_cosine_to_centroid": cosine,
                "family_distance_percentile": distance_percentile,
                "family_cosine_percentile": cosine_percentile,
                "family_distance_confidence": distance_confidence,
                "family_cosine_confidence": cosine_confidence,
                "family_combined_confidence": family_combined_confidence,
                "family_ood_distance_flag": family_ood_distance_flag,
                "family_ood_cosine_flag": family_ood_cosine_flag,
                "family_ood_flag": family_ood_flag,
                "family_edge_of_support_flag": family_edge_flag,
                "combined_confidence": joint_confidence,
            }
            support_rows.append(support_row)
            if better_pifc_support(support_row, best_support_row):
                best_support_row = support_row

        if best_support_row is None or not support_rows:
            continue

        support_species_n = int(len(support["support_species_all"]))
        support_species_n_conf25 = int(len(support["support_species_conf25"]))
        support_species_n_conf50 = int(len(support["support_species_conf50"]))
        support_clade_n = int(len(support["support_clade_all"]))
        support_clade_n_conf25 = int(len(support["support_clade_conf25"]))
        support_clade_n_conf50 = int(len(support["support_clade_conf50"]))
        breadth_confidence = max(
            0.0,
            min(1.0, support_species_n_conf25 / 2.0) if support_species_n_conf25 > 0 else 0.0,
            min(1.0, support_clade_n_conf25 / 2.0) if support_clade_n_conf25 > 0 else 0.0,
        )
        row_scores = np.sort(np.array([float(row["combined_confidence"]) for row in support_rows], dtype=float))[::-1]
        top2_scores = row_scores[: min(2, len(row_scores))]
        top3_scores = row_scores[: min(3, len(row_scores))]
        ood_or_edge_values = [
            bool(row["member_ood_flag"]) or bool(row["member_edge_of_support_flag"])
            for row in support_rows
        ]
        logistic_features = {
            "score_max": float(row_scores[0]),
            "score_top2_mean": float(top2_scores.mean()),
            "score_top3_mean": float(top3_scores.mean()),
            "score_noisy_or": float(1.0 - np.prod(1.0 - np.clip(row_scores, 0.0, 1.0))),
            "member_conf_max": float(max(float(row["member_combined_confidence"]) for row in support_rows)),
            "family_conf_max": float(max(float(row["family_combined_confidence"]) for row in support_rows)),
            "support_species_n": float(support_species_n),
            "support_species_n_conf25": float(support_species_n_conf25),
            "support_species_n_conf50": float(support_species_n_conf50),
            "support_clade_n": float(support_clade_n),
            "support_clade_n_conf25": float(support_clade_n_conf25),
            "support_clade_n_conf50": float(support_clade_n_conf50),
            "support_row_n": float(len(support_rows)),
            "ood_row_fraction": float(np.mean(ood_or_edge_values)) if ood_or_edge_values else 0.0,
        }
        pifc_logistic_score = score_pifc_logistic(pifc_id, logistic_features, pifc_logistic_model)
        best_support_combined_confidence = float(best_support_row["combined_confidence"])
        ood_flag = bool(best_support_row["member_ood_flag"] or best_support_row["family_ood_flag"])
        edge_flag = bool(
            bool(best_support_row["member_edge_of_support_flag"])
            or bool(best_support_row["family_edge_of_support_flag"])
        )

        candidate_row = {
            "query_id": query_id,
            "pifc_id": pifc_id,
            "support_species": best_support_row["support_species"],
            "support_cluster_label": best_support_row["support_cluster_label"],
            "support_cluster_rank_within_species": best_support_row["support_cluster_rank_within_species"],
            "nearest_centroid_sqdist": best_support_row["nearest_centroid_sqdist"],
            "d_min": best_support_row["d_min"],
            "combined_confidence": pifc_logistic_score,
            "pifc_logistic_score": pifc_logistic_score,
            "pifc_logistic_cutoff": PIFC_LOGISTIC_CALL_CUTOFF,
            "pifc_acceptance_score": pifc_logistic_score,
            "pifc_acceptance_threshold": (
                float(pifc_acceptance_model["threshold_lookup"][str(pifc_acceptance_model["decision_mode"])])
                if pifc_acceptance_model is not None
                else PIFC_LOGISTIC_CALL_CUTOFF
            ),
            "pifc_acceptance_decision_mode": (
                str(pifc_acceptance_model["decision_mode"])
                if pifc_acceptance_model is not None
                else "multi_call"
            ),
            "pifc_acceptance_model": (
                str(pifc_acceptance_model["model_name"])
                if pifc_acceptance_model is not None
                else "legacy_logistic_cutoff_only"
            ),
            "best_support_combined_confidence": best_support_combined_confidence,
            "confidence_label": raw_confidence_label(pifc_logistic_score, ood_flag, edge_flag),
            "ood_flag": ood_flag,
            "support_species_n": support_species_n,
            "support_species_n_conf25": support_species_n_conf25,
            "support_species_n_conf50": support_species_n_conf50,
            "emitted_as_call": False,
            "support_clade_n": support_clade_n,
            "support_clade_n_conf25": support_clade_n_conf25,
            "support_clade_n_conf50": support_clade_n_conf50,
            "member_combined_confidence": best_support_row["member_combined_confidence"],
            "member_ood_flag": best_support_row["member_ood_flag"],
            "member_edge_of_support_flag": best_support_row["member_edge_of_support_flag"],
            "family_support_species": best_support_row["family_support_species"],
            "family_support_cluster_label": best_support_row["family_support_cluster_label"],
            "family_nearest_sqdist": best_support_row["family_nearest_sqdist"],
            "family_cosine_to_centroid": best_support_row["family_cosine_to_centroid"],
            "family_distance_percentile": best_support_row["family_distance_percentile"],
            "family_cosine_percentile": best_support_row["family_cosine_percentile"],
            "family_distance_confidence": best_support_row["family_distance_confidence"],
            "family_cosine_confidence": best_support_row["family_cosine_confidence"],
            "family_combined_confidence": best_support_row["family_combined_confidence"],
            "family_ood_flag": best_support_row["family_ood_flag"],
            "family_edge_of_support_flag": best_support_row["family_edge_of_support_flag"],
            "support_breadth_confidence": breadth_confidence,
            **logistic_features,
        }
        candidate_rows.append(candidate_row)
    return finalize_pifc_candidates(candidate_rows, pifc_acceptance_model)


def predict_one_query_worker(
    query_row: dict[str, object],
) -> tuple[
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    list[dict[str, object]],
    dict[str, object],
    list[dict[str, object]],
]:
    manifest_records = _WORKER_STATE["manifest_records"]
    species_cache = _WORKER_STATE["species_cache"]
    calibration_lookup = _WORKER_STATE["calibration_lookup"]
    pifc_member_lookup = _WORKER_STATE["pifc_member_lookup"]
    species_to_clade = _WORKER_STATE["species_to_clade"]
    patterning_features = _WORKER_STATE["PATTERNING_FEATURES"]
    compositional_features = _WORKER_STATE["COMPOSITIONAL_FEATURES"]
    all_features = _WORKER_STATE["ALL_FEATURES"]
    compute_compositional_raw = _WORKER_STATE["compute_compositional_raw"]
    compute_patterning_zscores = _WORKER_STATE["compute_patterning_zscores"]
    stable_seed_from_key = _WORKER_STATE["stable_seed_from_key"]
    audit_level = str(_WORKER_STATE["audit_level"])
    keep_full_audit = audit_level == "full"

    query_id = str(query_row["idr_id"])
    seq = str(query_row["sequence"])
    seed = stable_seed_from_key(f"stage09_v3|{query_id}|{seq}")
    patterning = compute_patterning_zscores(seq, num_scrams=int(_WORKER_STATE["num_scrambles"]), seed=seed, engine="auto")
    patterning_vec = np.array([patterning[feature] for feature in patterning_features], dtype=float)
    np.clip(patterning_vec, -3.0, 3.0, out=patterning_vec)
    comp_raw = compute_compositional_raw(seq)
    comp_raw_vec = np.array([comp_raw[feature] for feature in compositional_features], dtype=float)
    vector_template = np.empty(len(all_features), dtype=float)
    vector_template[: len(patterning_features)] = patterning_vec

    all_cluster_rows = []
    query_species_top3_rows = []
    query_vector_rows = []
    best_species_row: dict[str, object] | None = None
    pifc_support: dict[str, dict[str, object]] = {}
    query_all_cluster_rows: list[dict[str, object]] = []

    for species_row in manifest_records:
        species = species_row["species"]
        cached = species_cache[species]
        comp_z_vec = np.divide(
            comp_raw_vec - cached["prior_mean_vec"],
            cached["prior_std_vec"],
            out=np.zeros_like(comp_raw_vec, dtype=float),
            where=cached["prior_std_vec"] != 0,
        )
        vector = vector_template.copy()
        vector[len(patterning_features) :] = comp_z_vec
        np.clip(vector[len(patterning_features) :], -3.0, 3.0, out=vector[len(patterning_features) :])
        if keep_full_audit:
            query_vector_rows.append(
                {"query_id": query_id, "species": species, **dict(zip(all_features, vector.tolist()))}
            )

        centroid_matrix = cached["centroid_matrix"]
        dist_vec = cdist(vector.reshape(1, -1), centroid_matrix, metric="sqeuclidean").ravel()
        order = np.argsort(dist_vec)
        species_calls: list[dict[str, object]] = []
        for rank_idx, cluster_idx in enumerate(order, start=1):
            next_idx = int(order[rank_idx]) if rank_idx < len(order) else int(cluster_idx)
            call = build_species_cluster_call(
                query_id=query_id,
                query_length=len(seq),
                species_row=species_row,
                cached=cached,
                calibration_lookup=calibration_lookup,
                pifc_member_lookup=pifc_member_lookup,
                dist_vec=dist_vec,
                cluster_idx=int(cluster_idx),
                cluster_rank=rank_idx,
                next_idx=next_idx,
            )
            if keep_full_audit:
                all_cluster_rows.append(call)
            query_all_cluster_rows.append(call)
            if rank_idx <= TOP_K_PER_SPECIES:
                species_calls.append(call)
                query_species_top3_rows.append(call)

            pifc_id = call["pifc_member_hit"]
            if rank_idx <= TOP_K_PER_SPECIES and pd.notna(pifc_id):
                pifc_id = str(pifc_id)
                entry = pifc_support.setdefault(
                    pifc_id,
                    {
                        "support_calls": [],
                        "support_species_all": set(),
                        "support_species_conf25": set(),
                        "support_species_conf50": set(),
                        "support_clade_all": set(),
                        "support_clade_conf25": set(),
                        "support_clade_conf50": set(),
                    },
                )
                species_str = str(call["species"])
                clade_str = str(species_to_clade[species_str])
                entry["support_calls"].append(call)
                entry["support_species_all"].add(species_str)
                entry["support_clade_all"].add(clade_str)
                if float(call["combined_confidence"]) >= 0.25:
                    entry["support_species_conf25"].add(species_str)
                    entry["support_clade_conf25"].add(clade_str)
                if float(call["combined_confidence"]) >= 0.50:
                    entry["support_species_conf50"].add(species_str)
                    entry["support_clade_conf50"].add(clade_str)

        if species_calls and better_species_call(species_calls[0], best_species_row):
            best_species_row = species_calls[0]

    assert best_species_row is not None
    global_top3_rows = select_global_topk_rows(pd.DataFrame(query_all_cluster_rows)).to_dict("records")
    pifc_candidate_rows, pifc_call_rows = build_pifc_rows(
        query_id=query_id,
        pifc_support=pifc_support,
    )
    summary_row = {
        "query_id": query_id,
        "query_length": int(len(seq)),
        "best_species": best_species_row["species"],
        "best_cluster_label": best_species_row["nearest_cluster_label"],
        "best_combined_confidence": best_species_row["combined_confidence"],
        "best_confidence_label": best_species_row["confidence_label"],
        "best_ood_flag": best_species_row["ood_flag"],
        "top_pifc_candidate": pifc_candidate_rows[0]["pifc_id"] if pifc_candidate_rows else pd.NA,
        "top_pifc_candidate_confidence": pifc_candidate_rows[0]["combined_confidence"] if pifc_candidate_rows else pd.NA,
        "top_pifc_call": pifc_call_rows[0]["pifc_id"] if pifc_call_rows else pd.NA,
    }
    return all_cluster_rows, query_species_top3_rows, global_top3_rows, pifc_candidate_rows, pifc_call_rows, summary_row, query_vector_rows


def main() -> None:
    args = parse_args()
    if args.num_scrambles < 1:
        raise ValueError("--num-scrambles must be >= 1")
    if args.threads < 1:
        raise ValueError("--threads must be >= 1")
    if not 0.0 <= args.pifc_cutoff <= 1.0:
        raise ValueError("--pifc-cutoff must be between 0 and 1")
    if args.pool_chunksize < 0:
        raise ValueError("--pool-chunksize must be >= 0")

    project_root = Path(args.project_root)
    reference_dir = Path(args.reference_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    runtime_state = build_runtime_state(project_root, reference_dir)
    if runtime_state["pifc_acceptance_model"] is not None:
        decision_mode = str(runtime_state["pifc_acceptance_model"]["decision_mode"])
        runtime_state["pifc_acceptance_model"]["threshold_lookup"][decision_mode] = float(args.pifc_cutoff)
    _WORKER_STATE.clear()
    _WORKER_STATE.update(runtime_state)
    reference_manifest = runtime_state["manifest_df"]
    reference_pifc = runtime_state["pifc_map"]
    cluster_score_calibrator = load_cluster_score_calibrator(reference_dir)
    cluster_function_reranker = load_cluster_function_reranker(reference_dir)
    selected_cluster_species = resolve_cluster_scope_species(args, reference_manifest)
    cluster_function_lookup = load_cluster_function_lookup(reference_manifest, reference_dir)
    pifc_function_lookup = load_pifc_function_lookup(reference_dir, project_root)

    bad_residues = runtime_state["BAD_RESIDUES"]

    if args.idr_input == "Y":
        query_df, normalized_fasta = load_query_idrs_from_idr_fasta(Path(args.input_fasta), bad_residues, output_dir)
        source_mode = "idr_fasta"
    else:
        query_df, normalized_fasta = run_mobidb_and_parse(
            input_fasta=Path(args.input_fasta),
            output_dir=output_dir,
            project_root=project_root,
            mobidb_threads=args.threads,
            mobidb_bin=args.mobidb_bin,
        )
        source_mode = "full_protein_fasta"

    if query_df.empty:
        clear_backend_prediction_outputs(output_dir)
        summary = pd.DataFrame(
            [
                {
                    "status": "no_query_idr_after_filtering",
                    "input_mode": source_mode,
                    "note": "No clean main IDR could be used for stage09 prediction.",
                }
            ]
        )
        summary.to_csv(output_dir / "stage09_summary.tsv", sep="\t", index=False)
        with (output_dir / "run_metadata.json").open("w") as handle:
            json.dump(
                {
                    "status": "no_query_idr_after_filtering",
                    "input_mode": source_mode,
                    "normalized_fasta": str(normalized_fasta),
                },
                handle,
                indent=2,
                ensure_ascii=False,
            )
        return

    validate_unique_query_ids(query_df, "idr_id", context="stage09 query input")

    query_records = query_df.to_dict("records")
    if args.threads == 1:
        init_worker(str(project_root), str(reference_dir), args.num_scrambles, args.audit_level)
        results = [predict_one_query_worker(query_row) for query_row in query_records]
    else:
        ctx = mp.get_context("fork")
        with ctx.Pool(
            processes=args.threads,
            initializer=init_worker,
            initargs=(str(project_root), str(reference_dir), args.num_scrambles, args.audit_level),
        ) as pool:
            if args.pool_chunksize > 0:
                results = pool.map(predict_one_query_worker, query_records, chunksize=args.pool_chunksize)
            else:
                results = pool.map(predict_one_query_worker, query_records)

    all_cluster_rows: list[dict[str, object]] = []
    per_species_top3_rows: list[dict[str, object]] = []
    global_top3_rows: list[dict[str, object]] = []
    pifc_candidate_rows: list[dict[str, object]] = []
    pifc_call_rows: list[dict[str, object]] = []
    per_query_summary_rows: list[dict[str, object]] = []
    query_vector_rows: list[dict[str, object]] = []
    for (
        current_all_cluster_rows,
        current_species_top3_rows,
        current_global_top3_rows,
        current_pifc_candidate_rows,
        current_pifc_call_rows,
        summary_row,
        current_vector_rows,
    ) in results:
        all_cluster_rows.extend(current_all_cluster_rows)
        per_species_top3_rows.extend(current_species_top3_rows)
        global_top3_rows.extend(current_global_top3_rows)
        pifc_candidate_rows.extend(current_pifc_candidate_rows)
        pifc_call_rows.extend(current_pifc_call_rows)
        per_query_summary_rows.append(summary_row)
        query_vector_rows.extend(current_vector_rows)

    global_top3_df = pd.DataFrame(global_top3_rows)
    global_top3_df = add_cluster_function_columns(global_top3_df, cluster_function_lookup)
    global_top3_df = finalize_cluster_confidence_columns(global_top3_df, cluster_score_calibrator)

    if args.audit_level == "full":
        all_cluster_df = pd.DataFrame(all_cluster_rows)
        all_cluster_df = add_cluster_function_columns(all_cluster_df, cluster_function_lookup)
        all_cluster_df = finalize_cluster_confidence_columns(all_cluster_df, cluster_score_calibrator)
        all_cluster_df.to_csv(
            output_dir / "per_all_reference_clusters.tsv.gz",
            sep="\t",
            index=False,
            compression="gzip",
        )
    per_species_df = pd.DataFrame(per_species_top3_rows)
    per_species_df = add_cluster_function_columns(per_species_df, cluster_function_lookup)
    per_species_df = finalize_cluster_confidence_columns(per_species_df, cluster_score_calibrator)
    per_species_df = apply_cluster_function_reranker(per_species_df, cluster_function_reranker)
    if cluster_function_reranker is not None:
        global_top3_df = select_global_topk_rows(per_species_df, TOP_K_GLOBAL)
    per_species_df.to_csv(output_dir / "per_species_top3_clusters.tsv", sep="\t", index=False)
    per_species_df[per_species_df["cluster_rank_within_species"].eq(1)].copy().to_csv(
        output_dir / "per_species_nearest_clusters.tsv", sep="\t", index=False
    )
    pd.DataFrame(per_query_summary_rows).to_csv(output_dir / "per_query_summary.tsv", sep="\t", index=False)

    pifc_candidate_columns = [
        "query_id",
        "pifc_id",
        "support_species",
        "support_cluster_label",
        "support_cluster_rank_within_species",
        "nearest_centroid_sqdist",
        "d_min",
        "combined_confidence",
        "pifc_logistic_score",
        "pifc_logistic_cutoff",
        "pifc_acceptance_score",
        "pifc_acceptance_threshold",
        "pifc_acceptance_decision_mode",
        "pifc_acceptance_model",
        "best_support_combined_confidence",
        "confidence_label",
        "ood_flag",
        "support_species_n",
        "support_species_n_conf25",
        "support_species_n_conf50",
        "emitted_as_call",
        "support_clade_n",
        "support_clade_n_conf25",
        "support_clade_n_conf50",
        "member_combined_confidence",
        "member_ood_flag",
        "member_edge_of_support_flag",
        "family_support_species",
        "family_support_cluster_label",
        "family_nearest_sqdist",
        "family_cosine_to_centroid",
        "family_distance_percentile",
        "family_cosine_percentile",
        "family_distance_confidence",
        "family_cosine_confidence",
        "family_combined_confidence",
        "family_ood_flag",
        "family_edge_of_support_flag",
        "support_breadth_confidence",
        "score_max",
        "score_top2_mean",
        "score_top3_mean",
        "score_noisy_or",
        "member_conf_max",
        "family_conf_max",
        "support_row_n",
        "ood_row_fraction",
        "query_candidate_n",
        "candidate_rank_within_query",
        "score_gap_from_best",
        "score_margin_to_next",
        "ood_flag_numeric",
        "member_edge_numeric",
        "family_edge_numeric",
    ]
    pifc_call_columns = [col for col in pifc_candidate_columns if col != "emitted_as_call"]
    pifc_candidate_df = add_pifc_function_columns(
        pd.DataFrame(pifc_candidate_rows, columns=pifc_candidate_columns),
        pifc_function_lookup,
    )
    pifc_call_df = add_pifc_function_columns(
        pd.DataFrame(pifc_call_rows, columns=pifc_call_columns),
        pifc_function_lookup,
    )
    pifc_candidate_df.to_csv(output_dir / "per_query_pifc_candidates.tsv", sep="\t", index=False)
    pifc_call_df.to_csv(output_dir / "per_query_pifc_calls.tsv", sep="\t", index=False)
    if args.audit_level == "full":
        pd.DataFrame(query_vector_rows).to_csv(
            output_dir / "per_species_query_90d.tsv.gz", sep="\t", index=False, compression="gzip"
        )
    user_cluster_df = build_user_cluster_predictions(
        global_top3_df,
        per_species_df,
        cluster_scope=args.cluster_scope,
        selected_species=selected_cluster_species,
    )
    user_cluster_df.to_csv(output_dir / "stage09_user_cluster_predictions.tsv", sep="\t", index=False)
    build_user_summary(
        user_cluster_df,
        pifc_call_df,
        pifc_candidate_df,
        cluster_scope=args.cluster_scope,
        selected_species=selected_cluster_species,
    ).to_csv(output_dir / "stage09_user_summary.tsv", sep="\t", index=False)
    function_rows = [
        {"species": species, "cluster_label": cluster_label, **values}
        for (species, cluster_label), values in sorted(cluster_function_lookup.items())
    ]
    pd.DataFrame(function_rows).to_csv(output_dir / "reference_cluster_function_lookup.tsv", sep="\t", index=False)
    pd.DataFrame(
        [{"species": species, "cluster_scope": args.cluster_scope} for species in selected_cluster_species]
    ).to_csv(output_dir / "stage09_cluster_scope_species.tsv", sep="\t", index=False)

    with (output_dir / "run_metadata.json").open("w") as handle:
        json.dump(
            {
                "project_root": str(project_root),
                "reference_dir": str(reference_dir),
                "input_fasta": str(Path(args.input_fasta).resolve()),
                "input_mode": source_mode,
                "normalized_query_fasta": str(normalized_fasta),
                "num_scrambles": args.num_scrambles,
                "threads": args.threads,
                "pool_chunksize": args.pool_chunksize,
                "audit_level": args.audit_level,
                "cluster_scope": args.cluster_scope,
                "cluster_scope_species": selected_cluster_species,
                "cluster_score_calibrator_path": cluster_score_calibrator["path"] if cluster_score_calibrator is not None else None,
                "cluster_score_scale": "calibrated_probability" if cluster_score_calibrator is not None else "raw_combined_confidence",
                "cluster_function_reranker_path": cluster_function_reranker["path"] if cluster_function_reranker is not None else None,
                "cluster_function_reranker_model": cluster_function_reranker["model_version"] if cluster_function_reranker is not None else None,
                "cluster_function_reranker_features": CLUSTER_FUNCTION_RERANKER_FEATURE_COLUMNS
                if cluster_function_reranker is not None
                else [],
                "panel_species_n": int(reference_manifest["species"].nunique()),
                "pifc_ids": sorted(reference_pifc["pifc_id"].astype(str).unique().tolist()),
                "stage08_reference": "graph_community_keggbase_ties",
                "parallel_backend": "multiprocessing.Pool(fork)",
                "patterning_engine_auto_selected": runtime_state["PATTERNING_ENGINE_AUTO_SELECTED"],
                "worker_state_preloaded_before_pool": True,
                "user_cluster_output": "stage09_user_cluster_predictions.tsv is the user-facing cluster/function output. If a frozen cluster-function reranker is present, global scope reports the top 3 reranked clusters from the full-panel per-species top3 candidate set; selected_species scope reports top 3 within each selected reference species, ordered by the same reranker. pIFC prediction is independent of cluster_scope.",
                "audit_cluster_output": f"Per-species top {TOP_K_PER_SPECIES} audit rows are written to per_species_top3_clusters.tsv; per_species_nearest_clusters.tsv is rank-1 only. Full all-cluster and per-species query-90D matrices are written only when --audit-level full.",
                "pifc_candidate_rule": "pIFC prediction is independent of --cluster-scope and always uses the full 17-species reference panel; pIFCs hit by at least one full-panel per-species top3 member cluster are emitted as candidates.",
                "pifc_call_rule": (
                    "Emit pIFC calls by first scoring full-panel candidate pIFCs with the frozen per-pIFC LogisticRegression candidate model, "
                    "then applying the pooled acceptance Logistic model to candidate rows, and finally keeping at most the top accepted pIFC per query."
                    if runtime_state["pifc_acceptance_model"] is not None
                    else "Emit pIFC calls when the frozen per-pIFC sklearn LogisticRegression L2 class_weight=balanced decision score is >= 0.90. The model uses aggregated pIFC support features from full-panel per-species top3 member-cluster hits and does not apply the previous hard member/family confidence gates."
                ),
                "pifc_call_thresholds": {
                    "score_column": (
                        "pifc_acceptance_score"
                        if runtime_state["pifc_acceptance_model"] is not None
                        else "pifc_logistic_score"
                    ),
                    "cutoff": (
                        float(runtime_state["pifc_acceptance_model"]["threshold_lookup"][str(runtime_state["pifc_acceptance_model"]["decision_mode"])])
                        if runtime_state["pifc_acceptance_model"] is not None
                        else PIFC_LOGISTIC_CALL_CUTOFF
                    ),
                    "decision_mode": (
                        str(runtime_state["pifc_acceptance_model"]["decision_mode"])
                        if runtime_state["pifc_acceptance_model"] is not None
                        else "multi_call"
                    ),
                    "model_artifact": (
                        str(reference_dir / PIFC_ACCEPTANCE_MODEL_FILENAME)
                        if runtime_state["pifc_acceptance_model"] is not None
                        else str(reference_dir / PIFC_LOGISTIC_MODEL_FILENAME)
                    ),
                    "feature_columns": (
                        PIFC_ACCEPTANCE_FEATURE_COLUMNS
                        if runtime_state["pifc_acceptance_model"] is not None
                        else PIFC_LOGISTIC_FEATURE_COLUMNS
                    ),
                    "upstream_candidate_score_column": "pifc_logistic_score",
                    "upstream_candidate_model_artifact": str(reference_dir / PIFC_LOGISTIC_MODEL_FILENAME),
                },
                "note": "Stage09 predictor v3 is refreshed against current stage08 graph-community pIFC-001..005 and does not preserve old PAF/M3 compatibility.",
            },
            handle,
            indent=2,
            ensure_ascii=False,
        )


if __name__ == "__main__":
    main()
