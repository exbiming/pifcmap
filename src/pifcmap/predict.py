from __future__ import annotations

import shlex
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

from .config import DEFAULT_OUTPUT_PREFIX
from .input_prep import prepare_input_fasta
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
    selected_species: str


def resolve_mode_args(args) -> str:
    mode_raw = getattr(args, "mode", None)
    if not mode_raw:
        return "prot"
    return normalize_mode(mode_raw)


def build_backend_plan(args) -> BackendPlan:
    mode = resolve_mode_args(args)
    public_scope, backend_scope, selected_species = resolve_cluster_scope_args(getattr(args, "selected_species", ""))
    if not getattr(args, "input", ""):
        raise UserInputError("Input FASTA is required. Use -i/--input.")

    output_dir = Path(getattr(args, "outdir", "") or ".").expanduser().resolve()
    prepared_input = prepare_input_fasta(str(args.input), output_dir)
    reference_dir = resolve_reference(args.reference, auto_install_default=True)
    validate_reference_dir(reference_dir)

    if args.num_scrambles < 1:
        raise UserInputError("--num-scrambles must be >= 1")
    if args.threads < 1:
        raise UserInputError("--threads must be >= 1")
    if not 0.0 <= args.pifc_cutoff <= 1.0:
        raise UserInputError("--pifc-cutoff must be between 0 and 1")
    if args.min_cluster_score is not None and not 0.0 <= args.min_cluster_score <= 1.0:
        raise UserInputError("--min-cluster-score must be between 0 and 1")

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
        selected_species=selected_species,
    )


def run_predict(args) -> int:
    plan = build_backend_plan(args)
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
        prefix=args.prefix or DEFAULT_OUTPUT_PREFIX,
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
        },
    )
    return 0
