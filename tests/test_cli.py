import hashlib
import tarfile
from types import SimpleNamespace

import pandas as pd
import pytest

from pifcmap.config import DEFAULT_REFERENCE_ARCHIVE, DEFAULT_REFERENCE_CHECKSUM
from pifcmap.cli import build_parser, main
from pifcmap.backends.nardini90_core import BAD_RESIDUES
from pifcmap.backends.run_stage09_predictor_v3 import (
    clear_backend_prediction_outputs,
    load_query_idrs_from_idr_fasta,
    resolve_reference_manifest_path,
)
from pifcmap.input_prep import prepare_input_fasta, read_and_validate_fasta
from pifcmap.predict import build_backend_plan, resolve_mode_args
from pifcmap.reference import UserInputError, check_reference_dir, install_reference, register_reference, resolve_reference
from pifcmap.report import build_user_facing_outputs


def test_predict_parser_accepts_mode():
    parser = build_parser()
    args = parser.parse_args(["-i", "in.fa", "-o", "output_path", "-m", "idr"])
    assert args.mode == "idr"
    assert args.outdir == "output_path"
    assert args.command is None


def test_mode_defaults_to_protein():
    parser = build_parser()
    args = parser.parse_args(["-i", "in.fa"])
    assert resolve_mode_args(args) == "prot"
    assert args.outdir == "."


def test_mobidb_bin_option_is_removed():
    parser = build_parser()
    with pytest.raises(SystemExit):
        parser.parse_args(["-i", "in.fa", "--mobidb-bin", "x"])


def test_output_path_long_option_accepts_path():
    parser = build_parser()
    args = parser.parse_args(["-i", "in.fa", "--output-path", "results", "-m", "idr"])
    assert args.outdir == "results"


def test_input_type_alias_accepts_idr_mode():
    parser = build_parser()
    args = parser.parse_args(["-i", "in.fa", "-o", "output_path", "--input-type", "idr"])
    assert resolve_mode_args(args) == "idr"


def test_predict_subcommand_is_rejected(capsys):
    assert main(["predict", "-i", "in.fa", "-o", "output_path", "-m", "idr"]) == 2
    captured = capsys.readouterr()
    assert "subcommand has been removed" in captured.err


def test_no_args_prints_help(capsys):
    assert main([]) == 0
    captured = capsys.readouterr()
    assert "pifcmap -i proteins.fa" in captured.out


def test_mode_conflict_fails():
    args = SimpleNamespace(mode="idr", input_type="protein")
    with pytest.raises(Exception, match="disagree"):
        resolve_mode_args(args)


def test_build_backend_plan_uses_default_output_and_validated_input(monkeypatch, tmp_path):
    input_fasta = tmp_path / "input.fa"
    input_fasta.write_text(">p1\nACDEFGHIK\n")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr("pifcmap.predict.resolve_reference", lambda *args, **kwargs: tmp_path / "reference")
    monkeypatch.setattr("pifcmap.predict.validate_reference_dir", lambda path: None)
    args = SimpleNamespace(
        mode=None,
        input_type=None,
        cluster_scope="global",
        input=str(input_fasta),
        outdir="",
        reference="plant17_v2026.04.23",
        selected_species="",
        num_scrambles=100000,
        threads=8,
        pifc_cutoff=0.85,
        cluster_topk=3,
        min_cluster_score=None,
        audit_level="compact",
    )

    plan = build_backend_plan(args)

    assert plan.mode == "prot"
    assert plan.output_dir == tmp_path
    assert plan.input_source_kind == "fasta_file"
    assert str(tmp_path / "pifcmap_input" / "validated_input.fasta") in plan.command


def test_ref_without_subcommand_exits_cleanly(capsys):
    assert main(["ref"]) == 0
    captured = capsys.readouterr()
    assert "usage: pifcmap" in captured.out


def test_prepare_input_accepts_raw_single_sequence(tmp_path):
    prepared = prepare_input_fasta("AAAAAADDDDDD", tmp_path / "out")
    assert prepared.source_kind == "raw_sequence"
    assert prepared.record_count == 1
    assert prepared.fasta_path.read_text() == ">query_1\nAAAAAADDDDDD\n"


def test_prepare_input_rejects_missing_fasta_path(tmp_path):
    with pytest.raises(UserInputError, match="not found"):
        prepare_input_fasta("missing.fa", tmp_path / "out")


def test_validate_fasta_rejects_sequence_before_header(tmp_path):
    input_fasta = tmp_path / "bad.fa"
    input_fasta.write_text("ACDEFG\n")
    with pytest.raises(UserInputError, match="line 1"):
        read_and_validate_fasta(input_fasta)


def test_validate_fasta_rejects_bad_record_with_line_number(tmp_path):
    input_fasta = tmp_path / "bad.fa"
    input_fasta.write_text(">good\nACDEFG\n>bad\nACD1EF\n")
    with pytest.raises(UserInputError, match="line 4"):
        read_and_validate_fasta(input_fasta)


def test_validate_fasta_rejects_stop_codon_before_prediction(tmp_path):
    input_fasta = tmp_path / "bad_stop.fa"
    input_fasta.write_text(">p1\nACDEFG*\n")
    with pytest.raises(UserInputError, match=r"unsupported amino-acid character\(s\): \*"):
        read_and_validate_fasta(input_fasta)


def _make_fake_reference(path):
    path.mkdir(parents=True)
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


def test_default_reference_auto_install_uses_installer(monkeypatch, tmp_path):
    installed = tmp_path / "refs" / "plant17_v2026.04.23"
    installed.mkdir(parents=True)
    monkeypatch.setattr("pifcmap.reference.DEFAULT_REFERENCE_ROOT", tmp_path / "empty_refs")

    def fake_install(name, **kwargs):
        assert name == "plant17_v2026.04.23"
        assert kwargs == {}
        return installed

    monkeypatch.setattr("pifcmap.reference.install_reference", fake_install)
    assert resolve_reference("plant17_v2026.04.23", auto_install_default=True) == installed


def test_ref_install_command_calls_installer(monkeypatch, tmp_path, capsys):
    installed = tmp_path / "refs" / "plant17_v2026.04.23"
    installed.mkdir(parents=True)

    def fake_install(name, *, force=False):
        assert name == "plant17_v2026.04.23"
        assert force is True
        return installed

    monkeypatch.setattr("pifcmap.cli.install_reference", fake_install)
    assert main(["ref", "install", "plant17_v2026.04.23", "--force"]) == 0
    captured = capsys.readouterr()
    assert f"installed\tplant17_v2026.04.23\t{installed}" in captured.out


def test_install_reference_from_configured_asset_url(monkeypatch, tmp_path):
    source = tmp_path / "asset_source" / "pifcmap-reference-plant17-v2026.04.23"
    _make_fake_reference(source)
    assets = tmp_path / "assets"
    assets.mkdir()
    archive = assets / DEFAULT_REFERENCE_ARCHIVE
    with tarfile.open(archive, "w:gz") as tar:
        tar.add(source, arcname=source.name)
    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    (assets / DEFAULT_REFERENCE_CHECKSUM).write_text(f"{digest}  {DEFAULT_REFERENCE_ARCHIVE}\n")

    monkeypatch.setenv("PIFCMAP_REFERENCE_DOWNLOAD_BASE_URL", assets.as_uri())
    target = install_reference("plant17_v2026.04.23", root=tmp_path / "refs")

    assert target == (tmp_path / "refs" / "plant17_v2026.04.23").resolve()
    assert check_reference_dir(target)["manifest_species_n"] == 1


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
