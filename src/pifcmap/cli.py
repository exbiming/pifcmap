from __future__ import annotations

import argparse
import sys
import textwrap

from .predict import run_predict
from .reference import PIFCMapError, check_reference_dir, list_references, register_reference, resolve_reference
from .version import APP_NAME, __version__


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pifcmap",
        description="Map plant IDRs onto cross-species grammar clusters and pIFC classes.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=textwrap.dedent(
            """\
            Typical workflow:
              1. pifcmap ref check plant17_v2026.04.23
              2. pifcmap predict -i my_idrs.fa -o out -m idr -r plant17_v2026.04.23

            Use 'pifcmap ref register' first if the Plant17 reference preset is not installed.
            """
        ),
    )
    parser.add_argument("--version", action="store_true", help="Print pIFCmap version and exit.")
    parser.add_argument("-V", action="store_true", dest="version_short", help="Short version flag.")

    subparsers = parser.add_subparsers(dest="command")
    predict = subparsers.add_parser(
        "predict",
        help="Predict cluster/function and pIFC assignments for IDR or protein FASTA input.",
    )
    predict.add_argument("-i", "--input", required=True, help="Input FASTA file.")
    predict.add_argument("-o", "--outdir", required=True, help="Output directory.")
    predict.add_argument(
        "-m",
        "--mode",
        choices=["idr", "prot", "protein"],
        help="Input mode: idr = sequences are already IDRs; prot/protein = full-length proteins.",
    )
    predict.add_argument(
        "--input-type",
        dest="input_type",
        choices=["idr", "protein"],
        help="Compatibility alias for --mode.",
    )
    predict.add_argument("-r", "--reference", default="", help="Reference preset name or bundle path, e.g. plant17_v2026.04.23.")
    predict.add_argument("-t", "--threads", type=int, default=8, help="Worker processes. Default: 8.")
    predict.add_argument("-n", "--num-scrambles", type=int, default=100000, help="NARDINI-style patterning scramble count. Default: 100000.")
    predict.add_argument(
        "-C",
        "--cluster-scope",
        default="global",
        choices=["global", "selected", "selected-species", "selected_species"],
        help="Cluster/function output scope. pIFC prediction always uses the full reference panel.",
    )
    predict.add_argument("-S", "--selected-species", default="", help="Comma-separated selected species; required with --cluster-scope selected.")
    predict.add_argument("-K", "--cluster-topk", type=int, default=3, help="Displayed cluster hits per query, current range 1-3. Default: 3.")
    predict.add_argument("-P", "--pifc-cutoff", type=float, default=0.85, help="Formal pIFC call threshold. Default: 0.85.")
    predict.add_argument("-A", "--audit-level", choices=["compact", "full"], default="compact", help="Audit output detail.")
    predict.add_argument("-v", "--verbose", action="store_true", help="Verbose wrapper logging.")
    predict.add_argument("--mobidb-bin", default="", help="Path to validated patched MobiDB-lite main entry for protein mode.")
    predict.add_argument("-M", "--min-cluster-score", type=float, default=None, help="Display filter for cluster hits only; does not change pIFC prediction.")
    predict.add_argument("--prefix", default="pifcmap", help="User-facing output prefix. Default: pifcmap.")

    ref = subparsers.add_parser("ref", help="Manage local pIFCmap reference bundles.")
    ref_subparsers = ref.add_subparsers(dest="ref_command")

    ref_list = ref_subparsers.add_parser("list", help="List locally registered reference presets.")
    ref_list.set_defaults(ref_action="list")

    ref_check = ref_subparsers.add_parser("check", help="Validate a reference bundle path or preset.")
    ref_check.add_argument("reference", help="Reference bundle path or preset name.")
    ref_check.set_defaults(ref_action="check")

    ref_register = ref_subparsers.add_parser("register", help="Register a local reference bundle under a preset name.")
    ref_register.add_argument("name", help="Preset name, e.g. plant17_v2026.04.23.")
    ref_register.add_argument("path", help="Existing reference bundle directory.")
    ref_register.add_argument("--copy", action="store_true", help="Copy the reference instead of creating a symlink.")
    ref_register.add_argument("--force", action="store_true", help="Replace an existing preset.")
    ref_register.set_defaults(ref_action="register")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if getattr(args, "version", False) or getattr(args, "version_short", False):
        print(f"{APP_NAME} {__version__}")
        return 0

    if args.command == "predict":
        try:
            return run_predict(args)
        except PIFCMapError as exc:
            print(f"[pIFCmap] {exc}", file=sys.stderr)
            return exc.exit_code
        except Exception as exc:  # noqa: BLE001
            print(f"[pIFCmap] Unexpected error: {exc}", file=sys.stderr)
            return 1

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
            if getattr(args, "ref_action", "") == "register":
                target = register_reference(args.name, args.path, copy=args.copy, force=args.force)
                print(f"registered\t{args.name}\t{target}")
                return 0
        except PIFCMapError as exc:
            print(f"[pIFCmap] {exc}", file=sys.stderr)
            return exc.exit_code
        parser.print_help()
        return 0

    parser.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
