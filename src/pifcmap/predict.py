from __future__ import annotations

import shlex
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

from .config import DEFAULT_NUM_SCRAMBLES, DEFAULT_OUTPUT_PREFIX, DEFAULT_PIFC_CUTOFF
from .input_prep import prepare_input_fasta, validate_output_prefix
from .outputs import clear_backend_outputs, clear_prepared_inputs, clear_public_outputs
from .provenance import reference_provenance, runtime_provenance
from .reference import ExternalDependencyError, UserInputError, normalize_selected_species, resolve_reference, validate_reference_dir
from .report import build_user_facing_outputs
from .version import __version__

PUBLIC_CLUSTER_TOPK = 3
PUBLIC_AUDIT_LEVEL = "compact"


def normalize_mode(mode: str) -> str:
    token = mode.strip().lower()
    if token in {"prot", "protein"}:
        return "prot"
    if token == "idr":
        return "idr"
    raise UserInputError(f"Unsupported mode: {mode}. Use idr or prot.")


def resolve_cluster_scope_args(selected_species_raw: str) -> tuple[str, str, str]:
    if not str(selected_species_raw or "").strip():
        return "global", "global", ""
    return "selected", "selected_species", normalize_selected_species(selected_species_raw)


@dataclass(frozen=True)
class BackendPlan:
    command: list[str]
    reference_dir: Path
    output_dir: Path
    public_scope: str
    mode: str
    input_source_kind: str
    input_record_count: int
    input_source_sha256: str
    validated_fasta_sha256: str
    selected_species: str
    prefix: str


def resolve_mode_args(args) -> str:
    mode_raw = getattr(args, "mode", None)
    if not mode_raw:
        return "prot"
    return normalize_mode(mode_raw)


def validate_prediction_args(args) -> str:
    if not getattr(args, "input", ""):
        raise UserInputError("Input FASTA is required. Use -i/--input.")

    prefix = validate_output_prefix(getattr(args, "prefix", "") or DEFAULT_OUTPUT_PREFIX)
    if args.num_scrambles < 1:
        raise UserInputError("--num-scrambles must be >= 1")
    if args.threads < 1:
        raise UserInputError("--threads must be >= 1")
    if not 0.0 <= args.pifc_cutoff <= 1.0:
        raise UserInputError("--pifc-cutoff must be between 0 and 1")
    if args.min_cluster_score is not None and not 0.0 <= args.min_cluster_score <= 1.0:
        raise UserInputError("--min-cluster-score must be between 0 and 1")
    return prefix


def build_backend_plan(args) -> BackendPlan:
    mode = resolve_mode_args(args)
    public_scope, backend_scope, selected_species = resolve_cluster_scope_args(getattr(args, "selected_species", ""))
    prefix = validate_prediction_args(args)

    output_dir = Path(getattr(args, "outdir", "") or ".").expanduser().resolve()
    prepared_input = prepare_input_fasta(str(args.input), output_dir)
    reference_dir = resolve_reference(args.reference, auto_install_default=True)
    validate_reference_dir(reference_dir)

    output_dir.mkdir(parents=True, exist_ok=True)

    backend_cmd = [
        sys.executable,
        "-m",
        "pifcmap.backends.run_stage09_predictor_v3",
        "--input-fasta",
        str(prepared_input.fasta_path),
        "--idr-input",
        "Y" if mode == "idr" else "N",
        "--reference-dir",
        str(reference_dir),
        "--output-dir",
        str(output_dir),
        "--num-scrambles",
        str(args.num_scrambles),
        "--threads",
        str(args.threads),
        "--audit-level",
        PUBLIC_AUDIT_LEVEL,
        "--cluster-scope",
        backend_scope,
        "--pifc-cutoff",
        str(args.pifc_cutoff),
    ]
    if selected_species:
        backend_cmd.extend(["--selected-species", selected_species])
    return BackendPlan(
        command=backend_cmd,
        reference_dir=reference_dir,
        output_dir=output_dir,
        public_scope=public_scope,
        mode=mode,
        input_source_kind=prepared_input.source_kind,
        input_record_count=prepared_input.record_count,
        input_source_sha256=prepared_input.source_sha256,
        validated_fasta_sha256=prepared_input.validated_fasta_sha256,
        selected_species=selected_species,
        prefix=prefix,
    )


def scientific_parameter_provenance(args) -> dict[str, object]:
    scrambles_is_default = int(args.num_scrambles) == DEFAULT_NUM_SCRAMBLES
    cutoff_is_default = float(args.pifc_cutoff) == DEFAULT_PIFC_CUTOFF
    return {
        "num_scrambles": int(args.num_scrambles),
        "num_scrambles_default": DEFAULT_NUM_SCRAMBLES,
        "num_scrambles_is_validated_default": scrambles_is_default,
        "pifc_cutoff": float(args.pifc_cutoff),
        "pifc_cutoff_default": DEFAULT_PIFC_CUTOFF,
        "pifc_cutoff_is_validated_default": cutoff_is_default,
        "all_scientific_defaults": scrambles_is_default and cutoff_is_default,
    }


def warn_nondefault_scientific_parameters(args) -> None:
    if int(args.num_scrambles) != DEFAULT_NUM_SCRAMBLES:
        print(
            f"[pIFCmap] WARNING: --num-scrambles={args.num_scrambles} overrides the validated default "
            f"of {DEFAULT_NUM_SCRAMBLES}.",
            file=sys.stderr,
        )
    if float(args.pifc_cutoff) != DEFAULT_PIFC_CUTOFF:
        print(
            f"[pIFCmap] WARNING: --pifc-cutoff={args.pifc_cutoff} overrides the validated default "
            f"of {DEFAULT_PIFC_CUTOFF}.",
            file=sys.stderr,
        )


def run_predict(args) -> int:
    prefix = validate_prediction_args(args)
    output_dir = Path(getattr(args, "outdir", "") or ".").expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    clear_backend_outputs(output_dir)
    clear_prepared_inputs(output_dir)
    clear_public_outputs(output_dir, prefix)
    plan = build_backend_plan(args)
    warn_nondefault_scientific_parameters(args)
    if args.verbose:
        print("[pIFCmap] backend command:")
        print(" ".join(shlex.quote(part) for part in plan.command))
    try:
        subprocess.run(plan.command, check=True)
    except subprocess.CalledProcessError as exc:
        raise ExternalDependencyError(
            f"Backend predictor failed with exit code {exc.returncode}. "
            f"Output path: {plan.output_dir}"
        ) from exc

    build_user_facing_outputs(
        plan.output_dir,
        prefix=plan.prefix,
        cluster_scope=plan.public_scope,
        cluster_topk=PUBLIC_CLUSTER_TOPK,
        min_cluster_score=args.min_cluster_score,
        wrapper_metadata={
            "pifcmap_version": __version__,
            "mode": plan.mode,
            "reference_dir": str(plan.reference_dir),
            "pifc_cutoff": float(args.pifc_cutoff),
            "threads": int(args.threads),
            "num_scrambles": int(args.num_scrambles),
            "cluster_scope_public": plan.public_scope,
            "selected_species": plan.selected_species,
            "input_source_kind": plan.input_source_kind,
            "input_record_count": int(plan.input_record_count),
            "input_provenance": {
                "source_sha256": plan.input_source_sha256,
                "validated_fasta_sha256": plan.validated_fasta_sha256,
            },
            "reference_provenance": reference_provenance(plan.reference_dir),
            "runtime_provenance": runtime_provenance(),
            "scientific_parameter_provenance": scientific_parameter_provenance(args),
        },
    )
    return 0
