from __future__ import annotations

import json
import shutil
from pathlib import Path

from .config import DEFAULT_OUTPUT_PREFIX


def _cluster_score_column(df: pd.DataFrame) -> str | None:
    for col in ["cluster_confidence_score", "confidence_score"]:
        if col in df.columns:
            return col
    return None


def build_user_facing_outputs(
    output_dir: Path,
    prefix: str = DEFAULT_OUTPUT_PREFIX,
    cluster_scope: str = "global",
    cluster_topk: int = 3,
    min_cluster_score: float | None = None,
    wrapper_metadata: dict[str, object] | None = None,
) -> None:
    import pandas as pd

    cluster_path = output_dir / "stage09_user_cluster_predictions.tsv"
    summary_path = output_dir / "stage09_user_summary.tsv"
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
        if min_cluster_score is not None and cluster_df is not None:
            top_by_query: dict[str, list[dict[str, object]]] = {}
            for query_id, subdf in cluster_df.groupby("query_id", sort=False):
                top_by_query[str(query_id)] = subdf.sort_values("prediction_rank").to_dict("records")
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
                best = hits[0]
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
