from __future__ import annotations

import json
import shutil
from pathlib import Path

import pandas as pd

from .config import DEFAULT_OUTPUT_PREFIX
from .outputs import clear_public_outputs


def _cluster_score_column(df: pd.DataFrame) -> str | None:
    for col in ["cluster_confidence_score", "confidence_score"]:
        if col in df.columns:
            return col
    return None


def _ordered_cluster_hits(cluster_df: pd.DataFrame) -> dict[str, list[dict[str, object]]]:
    sort_columns = [col for col in ["prediction_rank", "species", "nearest_cluster_label"] if col in cluster_df.columns]
    ordered_df = cluster_df.sort_values(sort_columns) if sort_columns else cluster_df
    return {
        str(query_id): subdf.to_dict("records")
        for query_id, subdf in ordered_df.groupby("query_id", sort=False)
    }


def best_ranked_cluster_hit(cluster_df: pd.DataFrame, cluster_scope: str) -> pd.Series:
    if cluster_df.empty:
        raise ValueError("Cannot select a best cluster from an empty table")
    if cluster_scope == "global" and "prediction_rank" in cluster_df.columns:
        return cluster_df.sort_values(
            ["prediction_rank", "species", "nearest_cluster_label"],
            ascending=[True, True, True],
        ).iloc[0]

    ranked = cluster_df.copy()
    status = (
        ranked["ood_status"]
        if "ood_status" in ranked.columns
        else pd.Series("", index=ranked.index, dtype=object)
    )
    status = status.fillna("").astype(str)
    ranked["_ood_sort"] = status.eq("out_of_distribution").astype(int)
    ranked["_edge_sort"] = status.eq("edge_of_support").astype(int)
    numeric_columns = {
        "_function_rerank_sort": "cluster_function_rerank_score",
        "_cluster_support_sort": "cluster_support_probability",
        "_confidence_sort": "raw_combined_confidence",
        "_dmin_sort": "margin_d_min",
        "_distance_sort": "distance",
    }
    for sort_col, source_col in numeric_columns.items():
        source = ranked[source_col] if source_col in ranked.columns else pd.Series(float("nan"), index=ranked.index)
        ranked[sort_col] = pd.to_numeric(source, errors="coerce")
    return ranked.sort_values(
        [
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
        ascending=[True, True, False, False, False, False, True, True, True],
        na_position="last",
    ).iloc[0]


def _best_cluster_hit(hits: list[dict[str, object]], cluster_scope: str) -> dict[str, object]:
    return best_ranked_cluster_hit(pd.DataFrame(hits), cluster_scope).to_dict()


def _prepare_summary_cluster_columns(summary_df: pd.DataFrame) -> pd.DataFrame:
    cluster_columns = [
        "cluster_top_hits",
        "best_cluster_species",
        "best_cluster_label",
        "best_cluster_confidence_score",
        "best_cluster_confidence_label",
        "best_cluster_margin_d_min",
        "best_cluster_distance",
        "best_cluster_ood_status",
        "best_cluster_hit",
    ]
    for col in cluster_columns:
        if col in summary_df.columns:
            summary_df[col] = summary_df[col].astype(object)
    return summary_df


def build_user_facing_outputs(
    output_dir: Path,
    prefix: str = DEFAULT_OUTPUT_PREFIX,
    cluster_scope: str = "global",
    cluster_topk: int = 3,
    min_cluster_score: float | None = None,
    wrapper_metadata: dict[str, object] | None = None,
) -> None:
    import pandas as pd

    clear_public_outputs(output_dir, prefix)

    cluster_path = output_dir / "stage09_user_cluster_predictions.tsv"
    user_summary_path = output_dir / "stage09_user_summary.tsv"
    status_summary_path = output_dir / "stage09_summary.tsv"
    summary_path = user_summary_path if user_summary_path.exists() else status_summary_path
    pifc_candidates_path = output_dir / "per_query_pifc_candidates.tsv"
    pifc_calls_path = output_dir / "per_query_pifc_calls.tsv"
    metadata_path = output_dir / "run_metadata.json"

    cluster_df = None
    if cluster_path.exists():
        cluster_df = pd.read_csv(cluster_path, sep="\t")
        score_col = _cluster_score_column(cluster_df)
        if min_cluster_score is not None and score_col is not None:
            cluster_df = cluster_df[cluster_df[score_col] >= float(min_cluster_score)].copy()

        if "prediction_rank" in cluster_df.columns:
            if cluster_scope == "selected":
                cluster_df = cluster_df[cluster_df["prediction_rank"] <= cluster_topk].copy()
            else:
                cluster_df = cluster_df[cluster_df["prediction_rank"] <= cluster_topk].copy()

        cluster_df.to_csv(output_dir / f"{prefix}_cluster_predictions.tsv", sep="\t", index=False)

    if summary_path.exists():
        summary_df = pd.read_csv(summary_path, sep="\t")
        if cluster_df is not None and "query_id" in summary_df.columns:
            summary_df = _prepare_summary_cluster_columns(summary_df)
            top_by_query = _ordered_cluster_hits(cluster_df)
            for idx, row in summary_df.iterrows():
                hits = top_by_query.get(str(row["query_id"]), [])
                if not hits:
                    for col in [
                        "cluster_top_hits",
                        "best_cluster_species",
                        "best_cluster_label",
                        "best_cluster_confidence_score",
                        "best_cluster_confidence_label",
                        "best_cluster_margin_d_min",
                        "best_cluster_distance",
                        "best_cluster_ood_status",
                        "best_cluster_hit",
                    ]:
                        if col in summary_df.columns:
                            summary_df.at[idx, col] = ""
                    continue
                best = _best_cluster_hit(hits, cluster_scope)
                top_strings = [
                    f"{hit.get('species', '')}|{hit.get('nearest_cluster_label', '')}:{hit.get('confidence_label', '')}/{hit.get('confidence_score', '')}"
                    for hit in hits
                ]
                summary_df.at[idx, "cluster_top_hits"] = "; ".join(top_strings)
                summary_df.at[idx, "best_cluster_species"] = best.get("species", "")
                summary_df.at[idx, "best_cluster_label"] = best.get("nearest_cluster_label", "")
                summary_df.at[idx, "best_cluster_confidence_score"] = best.get("confidence_score", "")
                summary_df.at[idx, "best_cluster_confidence_label"] = best.get("confidence_label", "")
                summary_df.at[idx, "best_cluster_margin_d_min"] = best.get("margin_d_min", "")
                summary_df.at[idx, "best_cluster_distance"] = best.get("distance", "")
                summary_df.at[idx, "best_cluster_ood_status"] = best.get("ood_status", "")
                summary_df.at[idx, "best_cluster_hit"] = f"{best.get('species', '')}|{best.get('nearest_cluster_label', '')}:{best.get('confidence_label', '')}/{best.get('confidence_score', '')}"
        summary_df.to_csv(output_dir / f"{prefix}_summary.tsv", sep="\t", index=False)

    if pifc_candidates_path.exists():
        shutil.copy2(pifc_candidates_path, output_dir / f"{prefix}_pifc_candidates.tsv")

    if pifc_calls_path.exists():
        shutil.copy2(pifc_calls_path, output_dir / f"{prefix}_pifc_calls.tsv")

    if metadata_path.exists():
        with metadata_path.open() as handle:
            payload = json.load(handle)
        payload["pifcmap_wrapper"] = {
            "user_prefix": prefix,
            "cluster_scope_public": cluster_scope,
            "cluster_topk_public": cluster_topk,
            "min_cluster_score_filter": min_cluster_score,
            **(wrapper_metadata or {}),
        }
        with (output_dir / f"{prefix}_run_metadata.json").open("w") as handle:
            json.dump(payload, handle, indent=2, ensure_ascii=False)
