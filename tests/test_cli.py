from types import SimpleNamespace

import pandas as pd
import pytest

from pifcmap.cli import build_parser, main
from pifcmap.backends.nardini90_core import BAD_RESIDUES
from pifcmap.backends.run_stage09_predictor_v3 import (
    clear_backend_prediction_outputs,
    load_query_idrs_from_idr_fasta,
    resolve_reference_manifest_path,
)
from pifcmap.predict import resolve_mode_args
from pifcmap.reference import UserInputError, check_reference_dir, register_reference
from pifcmap.report import build_user_facing_outputs


def test_predict_parser_accepts_mode():
    parser = build_parser()
    args = parser.parse_args(["predict", "-i", "in.fa", "-o", "out", "-m", "idr"])
    assert args.mode == "idr"


def test_input_type_alias_accepts_idr_mode():
    parser = build_parser()
    args = parser.parse_args(["predict", "-i", "in.fa", "-o", "out", "--input-type", "idr"])
    assert resolve_mode_args(args) == "idr"


def test_mode_conflict_fails():
    args = SimpleNamespace(mode="idr", input_type="protein")
    with pytest.raises(Exception, match="disagree"):
        resolve_mode_args(args)


def test_ref_without_subcommand_exits_cleanly(capsys):
    assert main(["ref"]) == 0
    captured = capsys.readouterr()
    assert "usage: pifcmap" in captured.out


def _make_fake_reference(path):
    path.mkdir()
    for name in [
        "cluster_score_calibrator_isotonic.tsv",
        "stage09_cluster_logistic_numeric_model.tsv",
        "cluster_calibration_quantiles.tsv",
        "pifc_member_clusters.tsv",
        "pifc_family_centroids.tsv",
        "pifc_family_calibration.tsv",
        "pifc_family_member_distances.tsv",
        "pifc_logistic_l2_balanced_model.tsv",
        "pifc_pooled_acceptance_model.tsv",
    ]:
        (path / name).write_text("x\n")
    for name in [
        "centroids.tsv",
        "prior.tsv",
        "assign.tsv",
        "qc.tsv",
        "summary.tsv",
    ]:
        (path / name).write_text("x\n")
    stage7 = path / "stage7"
    stage7.mkdir()
    cal = path / "calibration_raw"
    cal.mkdir()
    (cal / "arath_assignment_calibration.tsv.gz").write_text("x\n")
    (path / "stage09_reference_manifest.tsv").write_text(
        "species\tcentroid_path\tprior_path\tstage6_assignment_path\tstage6_mapping_qc_path\tstage6_cluster_summary_path\tstage7_dir\n"
        "arath\tcentroids.tsv\tprior.tsv\tassign.tsv\tqc.tsv\tsummary.tsv\tstage7\n"
    )


def test_reference_check_and_register(tmp_path):
    source = tmp_path / "ref_source"
    _make_fake_reference(source)
    summary = check_reference_dir(source)
    assert summary["manifest_species_n"] == 1

    target = register_reference("plant17_test", str(source), root=tmp_path / "refs")
    assert target.is_symlink()


@pytest.mark.parametrize("bad_name", ["../evil", "/tmp/evil", "foo/bar"])
def test_register_reference_rejects_path_like_names(tmp_path, bad_name):
    source = tmp_path / "ref_source"
    _make_fake_reference(source)
    with pytest.raises(UserInputError):
        register_reference(bad_name, str(source), root=tmp_path / "refs", force=True)


def test_predictor_resolves_reference_relative_manifest_paths(tmp_path):
    reference_dir = tmp_path / "reference"
    reference_dir.mkdir()
    assert resolve_reference_manifest_path(reference_dir, "source_files/arath/centroids.tsv") == (
        reference_dir / "source_files/arath/centroids.tsv"
    )
    assert resolve_reference_manifest_path(reference_dir, "/abs/path/centroids.tsv").as_posix() == "/abs/path/centroids.tsv"


def test_report_rebuilds_summary_after_cluster_topk(tmp_path):
    pd.DataFrame(
        [
            {
                "query_id": "q1",
                "query_length": 100,
                "prediction_rank": 1,
                "species": "arath",
                "nearest_cluster_label": "Cluster_1",
                "confidence_score": 0.9,
                "confidence_label": "high",
                "margin_d_min": 2.0,
                "distance": 1.0,
                "ood_status": "in_distribution",
            },
            {
                "query_id": "q1",
                "query_length": 100,
                "prediction_rank": 2,
                "species": "osat_jap",
                "nearest_cluster_label": "Cluster_2",
                "confidence_score": 0.8,
                "confidence_label": "high",
                "margin_d_min": 1.8,
                "distance": 1.2,
                "ood_status": "in_distribution",
            },
        ]
    ).to_csv(tmp_path / "stage09_user_cluster_predictions.tsv", sep="\t", index=False)
    pd.DataFrame(
        [
            {
                "query_id": "q1",
                "cluster_top_hits": "old_top3",
                "best_cluster_species": "old",
                "best_cluster_label": "old",
                "best_cluster_confidence_score": "old",
                "best_cluster_confidence_label": "old",
                "best_cluster_margin_d_min": "old",
                "best_cluster_distance": "old",
                "best_cluster_ood_status": "old",
                "best_cluster_hit": "old",
            }
        ]
    ).astype("string").to_csv(tmp_path / "stage09_user_summary.tsv", sep="\t", index=False)

    build_user_facing_outputs(tmp_path, cluster_topk=1)

    cluster_df = pd.read_csv(tmp_path / "pifcmap_cluster_predictions.tsv", sep="\t")
    summary_df = pd.read_csv(tmp_path / "pifcmap_summary.tsv", sep="\t")
    assert cluster_df["nearest_cluster_label"].tolist() == ["Cluster_1"]
    assert summary_df.loc[0, "cluster_top_hits"] == "arath|Cluster_1:high/0.9"
    assert summary_df.loc[0, "best_cluster_label"] == "Cluster_1"
    assert float(summary_df.loc[0, "best_cluster_confidence_score"]) == 0.9


def test_report_removes_stale_public_outputs_when_backend_has_no_prediction_tables(tmp_path):
    for name in [
        "pifcmap_cluster_predictions.tsv",
        "pifcmap_summary.tsv",
        "pifcmap_pifc_candidates.tsv",
        "pifcmap_pifc_calls.tsv",
        "pifcmap_run_metadata.json",
    ]:
        (tmp_path / name).write_text("stale\n")
    pd.DataFrame([{"status": "no_query_idr_after_filtering"}]).to_csv(
        tmp_path / "stage09_summary.tsv", sep="\t", index=False
    )

    build_user_facing_outputs(tmp_path)

    assert not (tmp_path / "pifcmap_cluster_predictions.tsv").exists()
    assert not (tmp_path / "pifcmap_pifc_candidates.tsv").exists()
    assert not (tmp_path / "pifcmap_pifc_calls.tsv").exists()
    assert not (tmp_path / "pifcmap_run_metadata.json").exists()
    assert pd.read_csv(tmp_path / "pifcmap_summary.tsv", sep="\t").loc[0, "status"] == "no_query_idr_after_filtering"


def test_clear_backend_prediction_outputs_removes_stale_backend_tables(tmp_path):
    stale_names = [
        "stage09_user_cluster_predictions.tsv",
        "stage09_user_summary.tsv",
        "per_query_pifc_candidates.tsv",
        "per_query_pifc_calls.tsv",
    ]
    for name in stale_names:
        (tmp_path / name).write_text("stale\n")

    clear_backend_prediction_outputs(tmp_path)

    assert all(not (tmp_path / name).exists() for name in stale_names)


def test_idr_fasta_rejects_stop_codon_before_patterning(tmp_path):
    input_fasta = tmp_path / "query.fa"
    input_fasta.write_text(">clean\nACDEFG\n>stop\nACD*EF\n")

    clean_df, clean_fasta = load_query_idrs_from_idr_fasta(input_fasta, BAD_RESIDUES, tmp_path)
    rejected_df = pd.read_csv(tmp_path / "input_idrs" / "input_idrs_rejected_bad_residue.tsv", sep="\t")

    assert clean_df["idr_id"].tolist() == ["clean"]
    assert clean_fasta.read_text() == ">clean\nACDEFG\n"
    assert rejected_df["idr_id"].tolist() == ["stop"]
