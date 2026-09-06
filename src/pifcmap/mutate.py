from __future__ import annotations

import json
import math
import shlex
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from random import Random

import numpy as np
import pandas as pd

from .config import DEFAULT_OUTPUT_PREFIX
from .input_prep import prepare_input_fasta, validate_output_prefix, write_fasta
from .outputs import clear_mutation_outputs
from .predict import (
    resolve_cluster_scope_args,
    resolve_mode_args,
    scientific_parameter_provenance,
    warn_nondefault_scientific_parameters,
)
from .provenance import reference_provenance, runtime_provenance
from .reference import ExternalDependencyError, UserInputError, resolve_reference, validate_reference_dir
from .version import __version__
from .backends.nardini90_core import (
    ALL_FEATURES,
    PATTERNING_FEATURES,
    PATTERNING_TYPE_NAMES,
    PATTERNING_TYPES,
    stable_seed_from_key,
)

MAX_BLOCK = 6
CHARGE_INTENSITIES = (0.50, 0.75, 1.00)
MUTATION_ALGORITHM_VERSION = "pifcmap_mutation_v1"

MUTABLE_PATTERNING_FEATURES = [
    feature
    for feature in PATTERNING_FEATURES
    if "-" in feature and feature.split("-", 1)[0] != feature.split("-", 1)[1]
]
CHARGE_RATIO_FEATURES = ["R/K Ratio", "E/D Ratio"]

REPORT_COLUMNS = [
    "effect_rank",
    "effect_level",
    "effect_reason",
    "query_id",
    "protein_id",
    "idr_id",
    "idr_start",
    "idr_end",
    "idr_length",
    "idr_sequence",
    "mutant_id",
    "mutant_sequence",
    "target_feature",
    "feature_priority",
    "mutation_type",
    "mutation_direction",
    "mutation_intensity",
    "mutable_position_n",
    "mutated_position_n",
    "mutated_positions",
    "wt_best_cluster_hit",
    "mutant_best_cluster_hit",
    "wt_cluster_top_hits",
    "mutant_cluster_top_hits",
    "wt_pifc_call",
    "mutant_pifc_call",
    "wt_top_pifc_candidate",
    "mutant_top_pifc_candidate",
    "target_feature_z_basis",
    "target_feature_wt_z",
    "target_feature_mut_z",
    "target_feature_delta",
    "delta_distance_to_wt_cluster",
    "grammar_delta_90d",
    "off_target_90d_delta",
]


@dataclass(frozen=True)
class MutationFeature:
    name: str
    mutation_type: str
    score_z: float
    direction_z: float
    priority: str


@dataclass(frozen=True)
class MutationResult:
    source_query_id: str
    mutant_id: str
    sequence: str
    target_feature: str
    feature_priority: str
    mutation_type: str
    mutation_direction: str
    mutation_intensity: str
    mutable_position_n: int
    mutated_positions: tuple[int, ...]
    generation_attempt: int


def _normal(value: object) -> str:
    if pd.isna(value):
        return ""
    text = str(value)
    if text.lower() in {"nan", "none", "<na>"}:
        return ""
    return text


def _safe_float(value: object) -> float:
    out = pd.to_numeric(pd.Series([value]), errors="coerce").iloc[0]
    return float(out) if pd.notna(out) else float("nan")


def _format_float(value: float, digits: int = 6) -> float | str:
    if math.isnan(value):
        return ""
    return round(float(value), digits)


def _position_string(positions: tuple[int, ...]) -> str:
    return ",".join(str(pos) for pos in positions)


def _patterning_group_positions(seq: str, group_name: str) -> list[int]:
    group_idx = PATTERNING_TYPE_NAMES.index(group_name)
    residues = set(PATTERNING_TYPES[group_idx])
    return [idx for idx, residue in enumerate(seq) if residue in residues]


def _changed_positions(original: str, mutated: str) -> tuple[int, ...]:
    return tuple(idx + 1 for idx, (old, new) in enumerate(zip(original, mutated, strict=True)) if old != new)


def mutate_patterning_feature(seq: str, feature: str, z_value: float, rng: Random) -> tuple[str, str, int, tuple[int, ...]] | None:
    group_a, group_b = feature.split("-", 1)
    positions_by_group = [
        _patterning_group_positions(seq, group_a),
        _patterning_group_positions(seq, group_b),
    ]
    if not positions_by_group[0] or not positions_by_group[1]:
        return None

    seq_list = list(seq)
    if z_value > 0:
        max_mutable = min(len(positions_by_group[0]), len(positions_by_group[1]))
        if max_mutable < 1:
            return None
        sampled = [rng.sample(positions, max_mutable) for positions in positions_by_group]
        final_positions = sorted(sampled[0] + sampled[1])
        group_values = [[seq[pos] for pos in group_positions] for group_positions in sampled]
        counts = [0, 0]
        for idx, position in enumerate(final_positions):
            group_idx = idx % 2
            seq_list[position] = group_values[group_idx][counts[group_idx]]
            counts[group_idx] += 1
        direction = "blocky_to_mixed"
        mutable_position_n = len(final_positions)
    elif z_value < 0:
        max_block = MAX_BLOCK
        lengths = [len(positions) for positions in positions_by_group]
        if min(lengths) < 1:
            return None
        chunk_n = max(math.ceil(length / max_block) for length in lengths)
        if chunk_n < 1:
            return None
        chunks_by_group = []
        for positions in positions_by_group:
            chunk_len = max(1, math.ceil(len(positions) / chunk_n))
            chunks_by_group.append([positions[idx : idx + chunk_len] for idx in range(0, len(positions), chunk_len)])

        final_positions = sorted(positions_by_group[0] + positions_by_group[1])
        write_idx = 0
        for chunk_idx in range(chunk_n):
            for group_idx in range(2):
                if chunk_idx >= len(chunks_by_group[group_idx]):
                    continue
                for original_pos in chunks_by_group[group_idx][chunk_idx]:
                    if write_idx >= len(final_positions):
                        return None
                    seq_list[final_positions[write_idx]] = seq[original_pos]
                    write_idx += 1
        direction = "mixed_to_blocky"
        mutable_position_n = len(final_positions)
    else:
        return None

    mutated = "".join(seq_list)
    if mutated == seq or sorted(mutated) != sorted(seq):
        return None
    changed = _changed_positions(seq, mutated)
    if not changed:
        return None
    return mutated, direction, mutable_position_n, changed


def mutate_charge_ratio_feature(
    seq: str,
    feature: str,
    median_z: float,
    intensity: float,
    rng: Random,
) -> tuple[str, str, int, tuple[int, ...]] | None:
    if feature == "R/K Ratio":
        source_residue, target_residue = ("K", "R") if median_z < 0 else ("R", "K")
    elif feature == "E/D Ratio":
        source_residue, target_residue = ("D", "E") if median_z < 0 else ("E", "D")
    else:
        return None

    positions = [idx for idx, residue in enumerate(seq) if residue == source_residue]
    if not positions:
        return None
    mutate_n = max(1, int(round(len(positions) * intensity)))
    mutate_n = min(mutate_n, len(positions))
    sampled = sorted(rng.sample(positions, mutate_n))
    seq_list = list(seq)
    for position in sampled:
        seq_list[position] = target_residue
    mutated = "".join(seq_list)
    changed = _changed_positions(seq, mutated)
    if not changed:
        return None
    return mutated, f"{source_residue}_to_{target_residue}", len(positions), changed


def build_feature_candidates(query_id: str, vectors_df: pd.DataFrame) -> list[MutationFeature]:
    subdf = vectors_df[vectors_df["query_id"].astype(str).eq(str(query_id))].copy()
    if subdf.empty:
        return []

    first_row = subdf.iloc[0]
    patterning: list[MutationFeature] = []
    for feature in MUTABLE_PATTERNING_FEATURES:
        z_value = _safe_float(first_row.get(feature, np.nan))
        if math.isnan(z_value) or z_value == 0:
            continue
        patterning.append(
            MutationFeature(
                name=feature,
                mutation_type="patterning",
                score_z=z_value,
                direction_z=z_value,
                priority="primary" if abs(z_value) >= 1 else "weak_fallback",
            )
        )
    patterning.sort(key=lambda item: (-abs(item.score_z), item.name))

    charge: list[MutationFeature] = []
    for feature in CHARGE_RATIO_FEATURES:
        if feature not in subdf.columns:
            continue
        median_z = float(pd.to_numeric(subdf[feature], errors="coerce").median())
        if math.isnan(median_z) or median_z == 0:
            continue
        charge.append(
            MutationFeature(
                name=feature,
                mutation_type="charge_ratio",
                score_z=median_z,
                direction_z=median_z,
                priority="primary" if abs(median_z) >= 1 else "weak_fallback",
            )
        )
    charge.sort(key=lambda item: (-abs(item.score_z), item.name))
    return patterning + charge


def generate_mutants_for_idr(
    query_id: str,
    seq: str,
    vectors_df: pd.DataFrame,
    mutants_per_idr: int,
    global_counter_start: int,
) -> tuple[list[MutationResult], int, str]:
    features = build_feature_candidates(query_id, vectors_df)
    if not features:
        return [], global_counter_start, "no_mutable_feature"

    results: list[MutationResult] = []
    seen_sequences = {seq}
    feature_index = 0
    attempt = 0
    max_attempts = max(100, 10 * mutants_per_idr * max(1, len(features)))
    global_counter = global_counter_start

    while len(results) < mutants_per_idr and attempt < max_attempts:
        feature = features[feature_index % len(features)]
        feature_index += 1
        attempt += 1
        intensities = CHARGE_INTENSITIES if feature.mutation_type == "charge_ratio" else (None,)

        for intensity in intensities:
            if len(results) >= mutants_per_idr:
                break
            intensity_label = "NA" if intensity is None else f"{int(round(float(intensity) * 100))}%"
            seed = stable_seed_from_key(
                f"{MUTATION_ALGORITHM_VERSION}|{query_id}|{seq}|{feature.name}|{intensity_label}|{attempt}"
            )
            rng = Random(seed)
            if feature.mutation_type == "patterning":
                mutation = mutate_patterning_feature(seq, feature.name, feature.direction_z, rng)
            else:
                assert intensity is not None
                mutation = mutate_charge_ratio_feature(seq, feature.name, feature.direction_z, float(intensity), rng)
            if mutation is None:
                continue
            mutated_seq, direction, mutable_position_n, changed_positions = mutation
            if mutated_seq in seen_sequences:
                continue
            seen_sequences.add(mutated_seq)
            global_counter += 1
            mutant_id = f"mut_{global_counter:06d}"
            results.append(
                MutationResult(
                    source_query_id=query_id,
                    mutant_id=mutant_id,
                    sequence=mutated_seq,
                    target_feature=feature.name,
                    feature_priority=feature.priority,
                    mutation_type=feature.mutation_type,
                    mutation_direction=direction,
                    mutation_intensity=intensity_label,
                    mutable_position_n=mutable_position_n,
                    mutated_positions=changed_positions,
                    generation_attempt=attempt,
                )
            )

    status = "ok" if len(results) >= mutants_per_idr else "insufficient_unique_mutants"
    return results, global_counter, status


def _read_clean_idrs(output_dir: Path, mode: str) -> pd.DataFrame:
    candidates = (
        [output_dir / "input_idrs" / "input_idrs_clean.tsv", output_dir / "derived_idrs" / "derived_idrs_clean.tsv"]
        if mode == "idr"
        else [output_dir / "derived_idrs" / "derived_idrs_clean.tsv", output_dir / "input_idrs" / "input_idrs_clean.tsv"]
    )
    for path in candidates:
        if path.exists():
            return pd.read_csv(path, sep="\t")
    return pd.DataFrame()


def _read_table(path: Path) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t")


def _read_vectors(path: Path) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t")


def _run_backend(
    *,
    input_fasta: Path,
    idr_input: str,
    reference_dir: Path,
    output_dir: Path,
    num_scrambles: int,
    threads: int,
    pifc_cutoff: float,
    backend_scope: str,
    selected_species: str,
    verbose: bool,
) -> None:
    command = [
        sys.executable,
        "-m",
        "pifcmap.backends.run_stage09_predictor_v3",
        "--input-fasta",
        str(input_fasta),
        "--idr-input",
        idr_input,
        "--reference-dir",
        str(reference_dir),
        "--output-dir",
        str(output_dir),
        "--num-scrambles",
        str(num_scrambles),
        "--threads",
        str(threads),
        "--audit-level",
        "full",
        "--cluster-scope",
        backend_scope,
        "--pifc-cutoff",
        str(pifc_cutoff),
    ]
    if selected_species:
        command.extend(["--selected-species", selected_species])
    if verbose:
        print("[pIFCmap] mutation backend command:")
        print(" ".join(shlex.quote(part) for part in command))
    try:
        subprocess.run(command, check=True)
    except subprocess.CalledProcessError as exc:
        raise ExternalDependencyError(
            f"Mutation backend predictor failed with exit code {exc.returncode}. Output path: {output_dir}"
        ) from exc


def _summary_lookup(df: pd.DataFrame) -> dict[str, dict[str, object]]:
    if df.empty or "query_id" not in df.columns:
        return {}
    return {str(row["query_id"]): row.to_dict() for _, row in df.iterrows()}


def _cluster_hit_lookup(df: pd.DataFrame) -> dict[str, list[str]]:
    if df.empty or "query_id" not in df.columns:
        return {}
    out: dict[str, list[str]] = {}
    for query_id, subdf in df.groupby("query_id", sort=False):
        hits = [
            f"{_normal(row.get('species'))}|{_normal(row.get('nearest_cluster_label'))}"
            for _, row in subdf.iterrows()
        ]
        out[str(query_id)] = hits
    return out


def _cluster_hit_string(summary_row: dict[str, object]) -> str:
    species = _normal(summary_row.get("best_cluster_species"))
    label = _normal(summary_row.get("best_cluster_label"))
    return f"{species}|{label}" if species or label else ""


def _all_cluster_distance_lookup(df: pd.DataFrame) -> dict[tuple[str, str, str], float]:
    if df.empty:
        return {}
    out: dict[tuple[str, str, str], float] = {}
    for _, row in df.iterrows():
        key = (
            str(row.get("query_id")),
            str(row.get("species")),
            str(row.get("nearest_cluster_label")),
        )
        out[key] = _safe_float(row.get("nearest_centroid_sqdist"))
    return out


def _vector_row(vectors_df: pd.DataFrame, query_id: str, species: str) -> pd.Series | None:
    subdf = vectors_df[
        vectors_df["query_id"].astype(str).eq(str(query_id))
        & vectors_df["species"].astype(str).eq(str(species))
    ]
    if subdf.empty:
        return None
    return subdf.iloc[0]


def _feature_value(vectors_df: pd.DataFrame, query_id: str, feature: str, mutation_type: str, species: str) -> tuple[float, str]:
    subdf = vectors_df[vectors_df["query_id"].astype(str).eq(str(query_id))]
    if subdf.empty or feature not in subdf.columns:
        return float("nan"), ""
    if mutation_type == "charge_ratio":
        return float(pd.to_numeric(subdf[feature], errors="coerce").median()), "median_17_species"
    row = _vector_row(vectors_df, query_id, species)
    if row is not None:
        return _safe_float(row.get(feature)), f"{species}_90d"
    return _safe_float(subdf.iloc[0].get(feature)), "patterning_first_species"


def _grammar_delta(
    wt_vectors: pd.DataFrame,
    mutant_vectors: pd.DataFrame,
    wt_query_id: str,
    mutant_id: str,
    species: str,
    target_feature: str,
) -> tuple[float, float]:
    wt_row = _vector_row(wt_vectors, wt_query_id, species)
    mutant_row = _vector_row(mutant_vectors, mutant_id, species)
    if wt_row is None or mutant_row is None:
        return float("nan"), float("nan")
    wt_values = pd.to_numeric(wt_row[ALL_FEATURES], errors="coerce").to_numpy(dtype=float)
    mutant_values = pd.to_numeric(mutant_row[ALL_FEATURES], errors="coerce").to_numpy(dtype=float)
    diff = mutant_values - wt_values
    grammar_delta = float(np.linalg.norm(diff))
    if target_feature in ALL_FEATURES:
        target_idx = ALL_FEATURES.index(target_feature)
        off_target = np.delete(diff, target_idx)
    else:
        off_target = diff
    return grammar_delta, float(np.linalg.norm(off_target))


def _pifc_transition(wt_call: str, mutant_call: str) -> tuple[bool, str]:
    if wt_call == mutant_call:
        return False, ""
    if wt_call and mutant_call:
        return True, "pifc_switched"
    if wt_call and not mutant_call:
        return True, "pifc_lost"
    if mutant_call and not wt_call:
        return True, "pifc_gained"
    return False, ""


def build_mutation_report(
    clean_df: pd.DataFrame,
    mutation_df: pd.DataFrame,
    wt_output_dir: Path,
    mutant_output_dir: Path,
) -> pd.DataFrame:
    wt_summary = _summary_lookup(_read_table(wt_output_dir / "stage09_user_summary.tsv"))
    mutant_summary = _summary_lookup(_read_table(mutant_output_dir / "stage09_user_summary.tsv"))
    wt_cluster_hits = _cluster_hit_lookup(_read_table(wt_output_dir / "stage09_user_cluster_predictions.tsv"))
    mutant_cluster_hits = _cluster_hit_lookup(_read_table(mutant_output_dir / "stage09_user_cluster_predictions.tsv"))
    wt_distances = _all_cluster_distance_lookup(_read_table(wt_output_dir / "per_all_reference_clusters.tsv.gz"))
    mutant_distances = _all_cluster_distance_lookup(_read_table(mutant_output_dir / "per_all_reference_clusters.tsv.gz"))
    wt_vectors = _read_vectors(wt_output_dir / "per_species_query_90d.tsv.gz")
    mutant_vectors = _read_vectors(mutant_output_dir / "per_species_query_90d.tsv.gz")

    clean_lookup = {
        str(row["idr_id"]): row.to_dict()
        for _, row in clean_df.iterrows()
        if "idr_id" in clean_df.columns
    }
    rows: list[dict[str, object]] = []
    for _, mutation in mutation_df.iterrows():
        source_query_id = str(mutation["source_query_id"])
        mutant_id = str(mutation["mutant_id"])
        clean_row = clean_lookup.get(source_query_id, {})
        wt_row = wt_summary.get(source_query_id, {})
        mutant_row = mutant_summary.get(mutant_id, {})

        wt_hit = _cluster_hit_string(wt_row)
        mutant_hit = _cluster_hit_string(mutant_row)
        wt_species = _normal(wt_row.get("best_cluster_species"))
        wt_label = _normal(wt_row.get("best_cluster_label"))
        wt_call = _normal(wt_row.get("pifc_call"))
        mutant_call = _normal(mutant_row.get("pifc_call"))
        transition, transition_reason = _pifc_transition(wt_call, mutant_call)
        mutant_hits = mutant_cluster_hits.get(mutant_id, [])
        wt_top_in_mutant_top = wt_hit in mutant_hits if wt_hit else False

        wt_distance = wt_distances.get((source_query_id, wt_species, wt_label), float("nan"))
        mutant_distance = mutant_distances.get((mutant_id, wt_species, wt_label), float("nan"))
        delta_distance = mutant_distance - wt_distance if not (math.isnan(wt_distance) or math.isnan(mutant_distance)) else float("nan")
        grammar_delta, off_target_delta = _grammar_delta(
            wt_vectors,
            mutant_vectors,
            source_query_id,
            mutant_id,
            wt_species,
            str(mutation["target_feature"]),
        )
        wt_feature_z, z_basis = _feature_value(
            wt_vectors,
            source_query_id,
            str(mutation["target_feature"]),
            str(mutation["mutation_type"]),
            wt_species,
        )
        mutant_feature_z, _ = _feature_value(
            mutant_vectors,
            mutant_id,
            str(mutation["target_feature"]),
            str(mutation["mutation_type"]),
            wt_species,
        )
        target_delta = mutant_feature_z - wt_feature_z if not (math.isnan(wt_feature_z) or math.isnan(mutant_feature_z)) else float("nan")

        if transition:
            effect_level = 4
            effect_reason = transition_reason
        elif wt_hit and mutant_hit and wt_hit != mutant_hit:
            effect_level = 3
            effect_reason = "cluster_top1_changed"
        elif wt_hit and not wt_top_in_mutant_top:
            effect_level = 2
            effect_reason = "wt_top1_cluster_lost_from_mutant_top_hits"
        elif not math.isnan(delta_distance) and delta_distance > 0:
            effect_level = 1
            effect_reason = "moved_farther_from_wt_cluster"
        else:
            effect_level = 0
            effect_reason = "no_major_prediction_change"

        rows.append(
            {
                "effect_rank": "",
                "effect_level": effect_level,
                "effect_reason": effect_reason,
                "query_id": source_query_id,
                "protein_id": _normal(clean_row.get("protein_id", source_query_id)),
                "idr_id": source_query_id,
                "idr_start": _normal(clean_row.get("start")),
                "idr_end": _normal(clean_row.get("end")),
                "idr_length": _normal(clean_row.get("length", len(str(clean_row.get("sequence", ""))))),
                "idr_sequence": _normal(clean_row.get("sequence")),
                "mutant_id": mutant_id,
                "mutant_sequence": _normal(mutation["mutant_sequence"]),
                "target_feature": _normal(mutation["target_feature"]),
                "feature_priority": _normal(mutation["feature_priority"]),
                "mutation_type": _normal(mutation["mutation_type"]),
                "mutation_direction": _normal(mutation["mutation_direction"]),
                "mutation_intensity": _normal(mutation["mutation_intensity"]),
                "mutable_position_n": int(mutation["mutable_position_n"]),
                "mutated_position_n": int(mutation["mutated_position_n"]),
                "mutated_positions": _normal(mutation["mutated_positions"]),
                "wt_best_cluster_hit": wt_hit,
                "mutant_best_cluster_hit": mutant_hit,
                "wt_cluster_top_hits": ";".join(wt_cluster_hits.get(source_query_id, [])),
                "mutant_cluster_top_hits": ";".join(mutant_hits),
                "wt_pifc_call": wt_call,
                "mutant_pifc_call": mutant_call,
                "wt_top_pifc_candidate": _normal(wt_row.get("top_pifc_candidate")),
                "mutant_top_pifc_candidate": _normal(mutant_row.get("top_pifc_candidate")),
                "target_feature_z_basis": z_basis,
                "target_feature_wt_z": _format_float(wt_feature_z),
                "target_feature_mut_z": _format_float(mutant_feature_z),
                "target_feature_delta": _format_float(target_delta),
                "delta_distance_to_wt_cluster": _format_float(delta_distance),
                "grammar_delta_90d": _format_float(grammar_delta),
                "off_target_90d_delta": _format_float(off_target_delta),
            }
        )

    if not rows:
        return pd.DataFrame(columns=REPORT_COLUMNS)
    report = pd.DataFrame(rows, columns=REPORT_COLUMNS)
    sort_df = report.assign(
        _delta_distance=pd.to_numeric(report["delta_distance_to_wt_cluster"], errors="coerce").fillna(float("-inf")),
        _grammar_delta=pd.to_numeric(report["grammar_delta_90d"], errors="coerce").fillna(float("-inf")),
        _mutated_position_n=pd.to_numeric(report["mutated_position_n"], errors="coerce").fillna(float("inf")),
    )
    sort_df = sort_df.sort_values(
        ["effect_level", "_delta_distance", "_grammar_delta", "_mutated_position_n", "mutant_id"],
        ascending=[False, False, False, True, True],
    ).drop(columns=["_delta_distance", "_grammar_delta", "_mutated_position_n"])
    sort_df["effect_rank"] = range(1, len(sort_df) + 1)
    return sort_df[REPORT_COLUMNS].reset_index(drop=True)


def _write_wt_summary(clean_df: pd.DataFrame, wt_output_dir: Path, output_path: Path) -> None:
    wt_summary = _read_table(wt_output_dir / "stage09_user_summary.tsv")
    if wt_summary.empty:
        pd.DataFrame().to_csv(output_path, sep="\t", index=False)
        return
    if not clean_df.empty and "idr_id" in clean_df.columns:
        meta_cols = [col for col in ["protein_id", "idr_id", "start", "end", "length", "sequence"] if col in clean_df.columns]
        merged = clean_df[meta_cols].merge(wt_summary, left_on="idr_id", right_on="query_id", how="right")
    else:
        merged = wt_summary
    merged.to_csv(output_path, sep="\t", index=False)


def _write_report_fasta(report: pd.DataFrame, fasta_path: Path) -> None:
    rows = []
    for row in report.itertuples(index=False):
        header = (
            f"{row.mutant_id} source={row.idr_id} rank={row.effect_rank} "
            f"effect_level={row.effect_level} feature={row.target_feature}"
        )
        rows.append((header, str(row.mutant_sequence)))
    write_fasta(fasta_path, rows)


def _validate_mutation_args(args) -> None:
    if getattr(args, "input", None) and getattr(args, "input_mutation", None):
        raise UserInputError("Use either -i/--input or -im/--input-mutation, not both.")
    if not getattr(args, "input_mutation", None):
        raise UserInputError("Mutation input is required. Use -im/--input-mutation.")
    if getattr(args, "mutants", None) is None:
        raise UserInputError("Mutation mode requires -k/--mutants.")
    if int(args.mutants) < 1:
        raise UserInputError("-k/--mutants must be >= 1.")
    if args.num_scrambles < 1:
        raise UserInputError("--num-scrambles must be >= 1.")
    if args.threads < 1:
        raise UserInputError("--threads must be >= 1.")
    if not 0.0 <= args.pifc_cutoff <= 1.0:
        raise UserInputError("--pifc-cutoff must be between 0 and 1.")
    if args.min_cluster_score is not None:
        raise UserInputError("--min-cluster-score is not supported in mutation mode.")


def run_mutation(args) -> int:
    _validate_mutation_args(args)
    mode = resolve_mode_args(args)
    public_scope, backend_scope, selected_species = resolve_cluster_scope_args(getattr(args, "selected_species", ""))
    prefix = validate_output_prefix(getattr(args, "prefix", "") or DEFAULT_OUTPUT_PREFIX)
    output_dir = Path(getattr(args, "outdir", "") or ".").expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    clear_mutation_outputs(output_dir, prefix)

    internal_dir = output_dir / "_pifcmap_internal"
    if internal_dir.is_symlink() or (internal_dir.exists() and not internal_dir.is_dir()):
        raise UserInputError(f"Reserved mutation work path is not a directory: {internal_dir}")
    if internal_dir.exists():
        shutil.rmtree(internal_dir)

    prepared_input = prepare_input_fasta(str(args.input_mutation), output_dir)
    reference_dir = resolve_reference(args.reference, auto_install_default=True)
    validate_reference_dir(reference_dir)
    warn_nondefault_scientific_parameters(args)
    input_provenance = {
        "source_sha256": prepared_input.source_sha256,
        "validated_fasta_sha256": prepared_input.validated_fasta_sha256,
    }
    reference_identity = reference_provenance(reference_dir)
    runtime_identity = runtime_provenance()
    parameter_identity = scientific_parameter_provenance(args)

    wt_output_dir = internal_dir / "wt"
    mutant_output_dir = internal_dir / "mutants"
    for path in [wt_output_dir, mutant_output_dir]:
        path.mkdir(parents=True, exist_ok=True)

    _run_backend(
        input_fasta=prepared_input.fasta_path,
        idr_input="Y" if mode == "idr" else "N",
        reference_dir=reference_dir,
        output_dir=wt_output_dir,
        num_scrambles=int(args.num_scrambles),
        threads=int(args.threads),
        pifc_cutoff=float(args.pifc_cutoff),
        backend_scope=backend_scope,
        selected_species=selected_species,
        verbose=bool(args.verbose),
    )

    clean_df = _read_clean_idrs(wt_output_dir, mode)
    wt_vectors = _read_vectors(wt_output_dir / "per_species_query_90d.tsv.gz")
    wt_summary_path = output_dir / f"{prefix}_mutation_wt_summary.tsv"
    report_path = output_dir / f"{prefix}_mutation_report.tsv"
    fasta_path = output_dir / f"{prefix}_mutants.fasta"
    metadata_path = output_dir / f"{prefix}_mutation_run_metadata.json"
    _write_wt_summary(clean_df, wt_output_dir, wt_summary_path)

    generation_rows: list[dict[str, object]] = []
    generation_status_rows: list[dict[str, object]] = []
    global_counter = 0
    for _, row in clean_df.iterrows():
        query_id = str(row["idr_id"])
        seq = str(row["sequence"])
        mutants, global_counter, status = generate_mutants_for_idr(
            query_id,
            seq,
            wt_vectors,
            int(args.mutants),
            global_counter,
        )
        generation_status_rows.append(
            {
                "query_id": query_id,
                "requested_mutants": int(args.mutants),
                "generated_mutants": len(mutants),
                "generation_status": status,
            }
        )
        for mutant in mutants:
            generation_rows.append(
                {
                    "source_query_id": mutant.source_query_id,
                    "mutant_id": mutant.mutant_id,
                    "mutant_sequence": mutant.sequence,
                    "target_feature": mutant.target_feature,
                    "feature_priority": mutant.feature_priority,
                    "mutation_type": mutant.mutation_type,
                    "mutation_direction": mutant.mutation_direction,
                    "mutation_intensity": mutant.mutation_intensity,
                    "mutable_position_n": mutant.mutable_position_n,
                    "mutated_position_n": len(mutant.mutated_positions),
                    "mutated_positions": _position_string(mutant.mutated_positions),
                    "generation_attempt": mutant.generation_attempt,
                }
            )

    mutation_df = pd.DataFrame(generation_rows)
    pd.DataFrame(generation_status_rows).to_csv(
        internal_dir / "mutation_generation_status.tsv",
        sep="\t",
        index=False,
    )
    mutation_df.to_csv(internal_dir / "mutation_manifest.tsv", sep="\t", index=False)

    if mutation_df.empty:
        empty_report = pd.DataFrame(columns=REPORT_COLUMNS)
        empty_report.to_csv(report_path, sep="\t", index=False)
        write_fasta(fasta_path, [])
        metadata = {
            "pifcmap_version": __version__,
            "mode": mode,
            "status": "no_mutants_generated",
            "input_source_kind": prepared_input.source_kind,
            "input_record_count": int(prepared_input.record_count),
            "clean_idr_n": int(len(clean_df)),
            "requested_mutants_per_idr": int(args.mutants),
            "generated_mutant_n": 0,
            "reference_dir": str(reference_dir),
            "pifc_cutoff": float(args.pifc_cutoff),
            "threads": int(args.threads),
            "num_scrambles": int(args.num_scrambles),
            "cluster_scope_public": public_scope,
            "selected_species": selected_species,
            "input_provenance": input_provenance,
            "reference_provenance": reference_identity,
            "runtime_provenance": runtime_identity,
            "scientific_parameter_provenance": parameter_identity,
            "mutation_algorithm_version": MUTATION_ALGORITHM_VERSION,
            "max_block": MAX_BLOCK,
            "charge_intensities": [int(value * 100) for value in CHARGE_INTENSITIES],
        }
        with metadata_path.open("w") as handle:
            json.dump(metadata, handle, indent=2, ensure_ascii=False)
        return 0

    mutant_input_fasta = internal_dir / "mutants_input.fasta"
    write_fasta(
        mutant_input_fasta,
        [(str(row["mutant_id"]), str(row["mutant_sequence"])) for _, row in mutation_df.iterrows()],
    )

    _run_backend(
        input_fasta=mutant_input_fasta,
        idr_input="Y",
        reference_dir=reference_dir,
        output_dir=mutant_output_dir,
        num_scrambles=int(args.num_scrambles),
        threads=int(args.threads),
        pifc_cutoff=float(args.pifc_cutoff),
        backend_scope=backend_scope,
        selected_species=selected_species,
        verbose=bool(args.verbose),
    )

    report = build_mutation_report(clean_df, mutation_df, wt_output_dir, mutant_output_dir)
    report.to_csv(report_path, sep="\t", index=False)
    _write_report_fasta(report, fasta_path)

    metadata = {
        "pifcmap_version": __version__,
        "mode": mode,
        "input_source_kind": prepared_input.source_kind,
        "input_record_count": int(prepared_input.record_count),
        "clean_idr_n": int(len(clean_df)),
        "requested_mutants_per_idr": int(args.mutants),
        "generated_mutant_n": int(len(mutation_df)),
        "reference_dir": str(reference_dir),
        "pifc_cutoff": float(args.pifc_cutoff),
        "threads": int(args.threads),
        "num_scrambles": int(args.num_scrambles),
        "cluster_scope_public": public_scope,
        "selected_species": selected_species,
        "input_provenance": input_provenance,
        "reference_provenance": reference_identity,
        "runtime_provenance": runtime_identity,
        "scientific_parameter_provenance": parameter_identity,
        "mutation_algorithm_version": MUTATION_ALGORITHM_VERSION,
        "mutation_rules": {
            "patterning": "Colab-derived blocky_to_mixed / mixed_to_blocky grammar rearrangement; composition preserving.",
            "charge_ratio": "Colab-derived R/K and E/D ratio mutation with 50/75/100 intensity sweep.",
            "composition_fraction_replacement": "disabled by default to avoid automatic target amino-acid selection.",
        },
        "max_block": MAX_BLOCK,
        "charge_intensities": [int(value * 100) for value in CHARGE_INTENSITIES],
        "wt_backend_output_dir": str(wt_output_dir),
        "mutant_backend_output_dir": str(mutant_output_dir),
        "user_outputs": {
            "mutants_fasta": str(fasta_path),
            "mutation_report": str(report_path),
            "wt_summary": str(wt_summary_path),
        },
    }
    with metadata_path.open("w") as handle:
        json.dump(metadata, handle, indent=2, ensure_ascii=False)
    return 0
