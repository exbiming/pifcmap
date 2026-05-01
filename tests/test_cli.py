from types import SimpleNamespace

import pytest

from pifcmap.cli import build_parser, main
from pifcmap.backends.run_stage09_predictor_v3 import resolve_reference_manifest_path
from pifcmap.predict import resolve_mode_args
from pifcmap.reference import check_reference_dir, register_reference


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


def test_predictor_resolves_reference_relative_manifest_paths(tmp_path):
    reference_dir = tmp_path / "reference"
    reference_dir.mkdir()
    assert resolve_reference_manifest_path(reference_dir, "source_files/arath/centroids.tsv") == (
        reference_dir / "source_files/arath/centroids.tsv"
    )
    assert resolve_reference_manifest_path(reference_dir, "/abs/path/centroids.tsv").as_posix() == "/abs/path/centroids.tsv"
