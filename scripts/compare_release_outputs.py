#!/usr/bin/env python3
"""Compare v1.2.2 scientific outputs against a v1.2.1 baseline.

The comparison deliberately excludes run metadata and the corrected user-summary
``best_cluster_*`` fields. All other tabular values must match, allowing only
1e-12 absolute floating-point noise in full-precision audit tables.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


TABLE_PATHS = [
    "input_idrs/input_idrs_clean.tsv",
    "input_idrs/input_idrs_rejected_bad_residue.tsv",
    "derived_idrs/derived_idrs_main.tsv",
    "derived_idrs/derived_extra_feature_summary.tsv",
    "derived_idrs/derived_idr_qc_summary.tsv",
    "derived_idrs/derived_idrs_clean.tsv",
    "per_all_reference_clusters.tsv.gz",
    "per_species_query_90d.tsv.gz",
    "per_species_top3_clusters.tsv",
    "per_species_nearest_clusters.tsv",
    "per_query_summary.tsv",
    "per_query_pifc_candidates.tsv",
    "per_query_pifc_calls.tsv",
    "stage09_user_cluster_predictions.tsv",
]

TEXT_PATHS = [
    "input_idrs/input_idrs_clean.fasta",
    "derived_idrs/derived_idrs_clean.fasta",
]

SUMMARY_PATH = "stage09_user_summary.tsv"
INTENTIONAL_SUMMARY_FIELDS = {
    "best_cluster_species",
    "best_cluster_label",
    "best_cluster_confidence_score",
    "best_cluster_confidence_label",
    "best_cluster_margin_d_min",
    "best_cluster_distance",
    "best_cluster_ood_status",
    "best_cluster_hit",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("baseline", type=Path, help="v1.2.1 backend output directory")
    parser.add_argument("candidate", type=Path, help="v1.2.2 backend output directory")
    parser.add_argument("--atol", type=float, default=1e-12)
    parser.add_argument("--report", type=Path)
    return parser.parse_args()


def compare_dataframes(left: pd.DataFrame, right: pd.DataFrame, atol: float) -> dict[str, object]:
    if list(left.columns) != list(right.columns):
        return {
            "status": "FAIL",
            "reason": "column mismatch",
            "baseline_columns": list(left.columns),
            "candidate_columns": list(right.columns),
        }
    if left.shape != right.shape:
        return {
            "status": "FAIL",
            "reason": "shape mismatch",
            "baseline_shape": list(left.shape),
            "candidate_shape": list(right.shape),
        }

    failures: list[dict[str, object]] = []
    max_abs_delta = 0.0
    for column in left.columns:
        left_numeric = pd.to_numeric(left[column], errors="coerce")
        right_numeric = pd.to_numeric(right[column], errors="coerce")
        left_nonnull = left[column].notna()
        right_nonnull = right[column].notna()
        numeric_column = bool(
            (left_numeric.notna() | ~left_nonnull).all()
            and (right_numeric.notna() | ~right_nonnull).all()
        )
        if numeric_column:
            left_values = left_numeric.to_numpy(dtype=float)
            right_values = right_numeric.to_numpy(dtype=float)
            equal = np.isclose(left_values, right_values, rtol=0.0, atol=atol, equal_nan=True)
            finite = np.isfinite(left_values) & np.isfinite(right_values)
            if finite.any():
                max_abs_delta = max(max_abs_delta, float(np.max(np.abs(left_values[finite] - right_values[finite]))))
        else:
            left_values = left[column].astype("string").fillna("<NA>").to_numpy(dtype=str)
            right_values = right[column].astype("string").fillna("<NA>").to_numpy(dtype=str)
            equal = left_values == right_values
        if not bool(np.all(equal)):
            mismatch_positions = np.flatnonzero(~equal)
            failures.append(
                {
                    "column": column,
                    "mismatch_n": int(len(mismatch_positions)),
                    "first_rows": mismatch_positions[:5].astype(int).tolist(),
                }
            )

    return {
        "status": "PASS" if not failures else "FAIL",
        "shape": list(left.shape),
        "max_abs_numeric_delta": max_abs_delta,
        "failures": failures,
    }


def compare_table(baseline: Path, candidate: Path, relative_path: str, atol: float) -> dict[str, object]:
    left_path = baseline / relative_path
    right_path = candidate / relative_path
    if not left_path.exists() and not right_path.exists():
        return {"status": "SKIP", "reason": "absent from both runs"}
    if left_path.exists() != right_path.exists():
        return {
            "status": "FAIL",
            "reason": "present in only one run",
            "baseline_exists": left_path.exists(),
            "candidate_exists": right_path.exists(),
        }
    def effectively_empty(path: Path) -> bool:
        size = path.stat().st_size
        return size == 0 or (size <= 4096 and not path.read_bytes().strip())

    left_empty = effectively_empty(left_path)
    right_empty = effectively_empty(right_path)
    if left_empty or right_empty:
        both_empty = left_empty and right_empty
        return {
            "status": "PASS" if both_empty else "FAIL",
            "reason": "both files are empty" if both_empty else "only one file is empty",
            "baseline_bytes": left_path.stat().st_size,
            "candidate_bytes": right_path.stat().st_size,
        }
    left = pd.read_csv(left_path, sep="\t")
    right = pd.read_csv(right_path, sep="\t")
    return compare_dataframes(left, right, atol)


def compare_summary(baseline: Path, candidate: Path, atol: float) -> dict[str, object]:
    left_path = baseline / SUMMARY_PATH
    right_path = candidate / SUMMARY_PATH
    if not left_path.exists() or not right_path.exists():
        return {
            "status": "FAIL",
            "reason": "summary missing",
            "baseline_exists": left_path.exists(),
            "candidate_exists": right_path.exists(),
        }
    left = pd.read_csv(left_path, sep="\t")
    right = pd.read_csv(right_path, sep="\t")
    keep = [column for column in left.columns if column not in INTENTIONAL_SUMMARY_FIELDS]
    if set(keep) != {column for column in right.columns if column not in INTENTIONAL_SUMMARY_FIELDS}:
        return {"status": "FAIL", "reason": "non-exempt summary column mismatch"}
    return compare_dataframes(left[keep], right[keep], atol)


def compare_text(baseline: Path, candidate: Path, relative_path: str) -> dict[str, object]:
    left_path = baseline / relative_path
    right_path = candidate / relative_path
    if not left_path.exists() and not right_path.exists():
        return {"status": "SKIP", "reason": "absent from both runs"}
    if left_path.exists() != right_path.exists():
        return {"status": "FAIL", "reason": "present in only one run"}
    left = left_path.read_bytes()
    right = right_path.read_bytes()
    return {
        "status": "PASS" if left == right else "FAIL",
        "baseline_bytes": len(left),
        "candidate_bytes": len(right),
    }


def write_markdown(report_path: Path, payload: dict[str, object]) -> None:
    lines = [
        "# pIFCmap v1.2.2 scientific-regression comparison",
        "",
        f"- baseline: `{payload['baseline']}`",
        f"- candidate: `{payload['candidate']}`",
        f"- floating-point absolute tolerance: `{payload['atol']}`",
        f"- overall status: **{payload['status']}**",
        "- intentional exclusion: corrected `best_cluster_*` fields in `stage09_user_summary.tsv`",
        "",
        "## Files",
        "",
    ]
    for name, result in payload["comparisons"].items():
        lines.append(f"- `{name}`: **{result['status']}**")
        if result.get("reason"):
            lines.append(f"  - {result['reason']}")
        if result.get("failures"):
            lines.append(f"  - mismatches: `{json.dumps(result['failures'], ensure_ascii=False)}`")
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    args = parse_args()
    baseline = args.baseline.expanduser().resolve()
    candidate = args.candidate.expanduser().resolve()
    comparisons: dict[str, dict[str, object]] = {}
    for relative_path in TABLE_PATHS:
        comparisons[relative_path] = compare_table(baseline, candidate, relative_path, args.atol)
    comparisons[SUMMARY_PATH] = compare_summary(baseline, candidate, args.atol)
    for relative_path in TEXT_PATHS:
        comparisons[relative_path] = compare_text(baseline, candidate, relative_path)

    compared_n = sum(result["status"] != "SKIP" for result in comparisons.values())
    failed_n = sum(result["status"] == "FAIL" for result in comparisons.values())
    payload: dict[str, object] = {
        "baseline": str(baseline),
        "candidate": str(candidate),
        "atol": args.atol,
        "compared_n": compared_n,
        "failed_n": failed_n,
        "status": "PASS" if compared_n > 0 and failed_n == 0 else "FAIL",
        "comparisons": comparisons,
    }
    if args.report:
        write_markdown(args.report.expanduser().resolve(), payload)
    print(json.dumps(payload, indent=2, ensure_ascii=False))
    return 0 if payload["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
