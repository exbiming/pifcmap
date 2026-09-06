from __future__ import annotations

import argparse
import sys
import textwrap

from .config import DEFAULT_NUM_SCRAMBLES, DEFAULT_PIFC_CUTOFF, DEFAULT_REFERENCE_PRESET
from .health import check_runtime_dependencies
from .io import load_species_uniprot_codes
from .predict import run_predict
from .reference import (
    PIFCMapError,
    UserInputError,
    check_reference_dir,
    install_reference,
    list_references,
    register_reference,
    resolve_reference,
)
from .version import APP_NAME, __version__


def _print_reference_install_summary(reference_name: str, target) -> None:
    summary = check_reference_dir(target, strict_external_paths=True)
    print("reference\tstatus\tpath\tmanifest_species_n\tcalibration_raw_file_n")
    print(
        f"{reference_name}\tok\t{summary['reference_dir']}\t"
        f"{summary['manifest_species_n']}\t{summary['calibration_raw_file_n']}"
    )


class PIFCMapArgumentParser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        self.print_usage(sys.stderr)
        self.exit(2, f"{self.prog}: error: {message}\nRun: pifcmap -h\n")


def add_predict_arguments(parser: argparse.ArgumentParser) -> None:
    uniprot_codes = ", ".join(load_species_uniprot_codes())
    input_group = parser.add_mutually_exclusive_group()
    input_group.add_argument("-i", "--input", help="Input FASTA file path, or one raw single protein/IDR sequence.")
    input_group.add_argument(
        "-im",
        "--input-mutation",
        dest="input_mutation",
        help="Mutation mode input FASTA file path, or one raw single protein/IDR sequence.",
    )
    parser.add_argument(
        "-o",
        "--output-path",
        dest="outdir",
        metavar="OUTPUT_PATH",
        default=".",
        help="Output path for pIFCmap result files. Default: current directory.",
    )
    parser.add_argument(
        "-m",
        "--mode",
        choices=["idr", "prot", "protein"],
        help="Input mode: idr = sequences are already IDRs; prot/protein = full-length proteins. Default: prot.",
    )
    parser.add_argument(
        "-r",
        "--reference",
        default=DEFAULT_REFERENCE_PRESET,
        help=f"Reference preset name or bundle path. Default: {DEFAULT_REFERENCE_PRESET}.",
    )
    parser.add_argument("-t", "--threads", type=int, default=8, help="Worker processes. Default: 8.")
    parser.add_argument(
        "-n",
        "--num-scrambles",
        type=int,
        default=DEFAULT_NUM_SCRAMBLES,
        help=f"NARDINI-style patterning scramble count. Default: {DEFAULT_NUM_SCRAMBLES}.",
    )
    parser.add_argument(
        "-s",
        "--selected-species",
        default="",
        help=(
            "Comma-separated Plant17 reference species for cluster/function output. "
            "Accepts pIFCmap labels, scientific names, or UniProt codes. "
            "Returns up to three ranked cluster/function hits per selected species; "
            f"pIFC inference still uses all 17 references. UniProt codes: {uniprot_codes}. Omit for global output."
        ),
    )
    parser.add_argument(
        "-p",
        "--pifc-cutoff",
        type=float,
        default=DEFAULT_PIFC_CUTOFF,
        help=f"Formal pIFC call threshold. Default: {DEFAULT_PIFC_CUTOFF}.",
    )
    parser.add_argument("-c", "--min-cluster-score", type=float, default=None, help="Display filter for cluster hits only; does not change pIFC prediction.")
    parser.add_argument("-k", "--mutants", type=int, default=None, help="Mutation mode only: mutants to generate per IDR.")
    parser.add_argument("-v", "--verbose", action="store_true", help="Verbose wrapper logging.")
    parser.add_argument("--prefix", default="pifcmap", help="User-facing output prefix. Default: pifcmap.")


def build_parser() -> argparse.ArgumentParser:
    parser = PIFCMapArgumentParser(
        prog="pifcmap",
        description="Map plant IDRs onto cross-species grammar clusters and pIFC classes.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=textwrap.dedent(
            """\
            Typical workflow:
              pifcmap -i proteins.fa
              pifcmap -im proteins.fa -o mutation_out -k 100

            The default Plant17 reference is installed automatically on first use.
            Full-length protein FASTA is the default input mode; use '-m idr' for pre-called IDRs.
            Mutation mode generates -k grammar mutants per IDR and sorts them by predicted effect.
            Omit '-s/--selected-species' for global cluster/function output.
            Use 'pifcmap ref ...' only for reference management.
            """
        ),
    )
    parser.add_argument("--version", action="store_true", help="Print pIFCmap version and exit.")
    add_predict_arguments(parser)

    subparsers = parser.add_subparsers(dest="command")

    ref = subparsers.add_parser("ref", help="Manage local pIFCmap reference bundles.")
    ref_subparsers = ref.add_subparsers(dest="ref_command")

    ref_list = ref_subparsers.add_parser("list", help="List locally registered reference presets.")
    ref_list.set_defaults(ref_action="list")

    ref_check = ref_subparsers.add_parser("check", help="Validate a reference bundle path or preset.")
    ref_check.add_argument("reference", help="Reference bundle path or preset name.")
    ref_check.set_defaults(ref_action="check")

    ref_install = ref_subparsers.add_parser("install", help="Install the default Plant17 reference from GitHub Release assets.")
    ref_install.add_argument("reference", nargs="?", default=DEFAULT_REFERENCE_PRESET, help=f"Reference preset to install. Default: {DEFAULT_REFERENCE_PRESET}.")
    ref_install.add_argument("--force", action="store_true", help="Reinstall even if the preset already exists.")
    ref_install.set_defaults(ref_action="install")

    ref_register = ref_subparsers.add_parser("register", help="Register a local reference bundle under a preset name.")
    ref_register.add_argument("name", help="Preset name, e.g. plant17_v2026.04.23.")
    ref_register.add_argument("path", help="Existing reference bundle directory.")
    ref_register.add_argument("--copy", action="store_true", help="Copy the reference instead of creating a symlink.")
    ref_register.add_argument("--force", action="store_true", help="Replace an existing preset.")
    ref_register.set_defaults(ref_action="register")
    return parser


def main(argv: list[str] | None = None) -> int:
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    if raw_argv and raw_argv[0] == "predict":
        print(
            "[pIFCmap] The 'predict' subcommand has been removed. "
            "Use: pifcmap -i input.fa\nRun: pifcmap -h",
            file=sys.stderr,
        )
        return 2

    parser = build_parser()
    if not raw_argv:
        parser.print_help()
        return 0
    args = parser.parse_args(raw_argv)

    if getattr(args, "version", False):
        dependency_errors = check_runtime_dependencies()
        if dependency_errors:
            print(f"[pIFCmap] Runtime dependency check failed for {APP_NAME} {__version__}.", file=sys.stderr)
            for error in dependency_errors:
                print(f"[pIFCmap] missing/broken: {error}", file=sys.stderr)
            print("[pIFCmap] Reinstall dependencies with environment.yml, then rerun pifcmap --version.", file=sys.stderr)
            return 1
        print(f"{APP_NAME} {__version__}")
        return 0

    if args.command == "ref":
        try:
            if getattr(args, "ref_action", "") == "list":
                rows = list_references()
                if not rows:
                    print("No local references registered.")
                    return 0
                print("name\tstatus\tpath")
                for row in rows:
                    print(f"{row['name']}\t{row['status']}\t{row['path']}")
                return 0
            if getattr(args, "ref_action", "") == "check":
                reference_dir = resolve_reference(args.reference)
                summary = check_reference_dir(reference_dir, strict_external_paths=True)
                print("reference_dir\tstatus\tmanifest_species_n\tabsolute_manifest_path_n\tcalibration_raw_file_n")
                print(
                    f"{summary['reference_dir']}\tok\t{summary['manifest_species_n']}\t"
                    f"{summary['absolute_manifest_path_n']}\t{summary['calibration_raw_file_n']}"
                )
                return 0
            if getattr(args, "ref_action", "") == "install":
                target = install_reference(args.reference, force=args.force)
                _print_reference_install_summary(args.reference, target)
                return 0
            if getattr(args, "ref_action", "") == "register":
                target = register_reference(args.name, args.path, copy=args.copy, force=args.force)
                print(f"registered\t{args.name}\t{target}")
                return 0
        except PIFCMapError as exc:
            hint = "\nRun: pifcmap -h" if isinstance(exc, UserInputError) else ""
            print(f"[pIFCmap] {exc}{hint}", file=sys.stderr)
            return exc.exit_code
        parser.print_help()
        return 0

    try:
        if getattr(args, "input_mutation", None):
            from .mutate import run_mutation

            return run_mutation(args)
        if getattr(args, "mutants", None) is not None:
            raise UserInputError("-k/--mutants is only valid with -im/--input-mutation.")
        return run_predict(args)
    except PIFCMapError as exc:
        hint = "\nRun: pifcmap -h" if isinstance(exc, UserInputError) else ""
        print(f"[pIFCmap] {exc}{hint}", file=sys.stderr)
        return exc.exit_code
    except Exception as exc:  # noqa: BLE001
        print(f"[pIFCmap] Unexpected error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
