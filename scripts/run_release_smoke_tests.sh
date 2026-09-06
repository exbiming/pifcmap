#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BASE_ROOT="${1:-/tmp/pifcmap_release_smoke}"
RUN_ROOT="${BASE_ROOT%/}/run_$(date +%Y%m%d_%H%M%S)"
INPUT_DIR="$RUN_ROOT/inputs"
LOG_DIR="$RUN_ROOT/logs"
REPORT="$RUN_ROOT/smoke_test_report.md"
PIFCMAP_BIN="${PIFCMAP_BIN:-pifcmap}"
PYTHON_BIN="${PIFCMAP_PYTHON_BIN:-python}"

mkdir -p "$INPUT_DIR" "$LOG_DIR"
unset PYTHONPATH
export PIFCMAP_REFERENCE_ROOT="${PIFCMAP_REFERENCE_ROOT:-$RUN_ROOT/references}"

record_pass() {
  echo "- PASS: $1" >> "$REPORT"
}

record_fail() {
  echo "- FAIL: $1" >> "$REPORT"
  echo "  - $2" >> "$REPORT"
  echo "Smoke test failed: $1" >&2
  echo "$2" >&2
  exit 1
}

if ! command -v "$PIFCMAP_BIN" >/dev/null 2>&1; then
  echo "Installed pIFCmap executable not found: $PIFCMAP_BIN" >&2
  exit 1
fi
if ! command -v "$PYTHON_BIN" >/dev/null 2>&1; then
  echo "Environment Python executable not found: $PYTHON_BIN" >&2
  exit 1
fi

PACKAGE_PATH="$($PYTHON_BIN -c 'from pathlib import Path; import pifcmap; print(Path(pifcmap.__file__).resolve())')"
case "$PACKAGE_PATH" in
  "$REPO_ROOT"/*)
    echo "Refusing source-tree smoke test; imported package is $PACKAGE_PATH" >&2
    exit 1
    ;;
esac

cat > "$INPUT_DIR/idr_multi.fa" <<'EOF'
>mini_idr
MSTNQSTNQSTNQSTNQSTNQSTNQSTNQSTN
>mutable_idr
KKKKKKKKKKDDDDDDDDDDSSSSSSSSSSGGGGGGGGGG
EOF

cat > "$INPUT_DIR/protein_multi.fa" <<'EOF'
>protein_query_1
MSTNQSTNQSTNQSTNQSTNQSTNQSTNQSTN
>protein_query_2
MKKKKKKKKKKDDDDDDDDDDSSSSSSSSSSGGGGGGGGGGN
EOF

cat > "$INPUT_DIR/no_mutable_idr.fa" <<'EOF'
>no_mutable
MSTNQSTNQSTNQSTNQSTNQSTNQSTNQSTN
EOF

cat > "$INPUT_DIR/bad_no_header.fa" <<'EOF'
ACDEFGHIK
EOF

cat > "$INPUT_DIR/bad_stop.fa" <<'EOF'
>bad_stop
ACDEFG*
EOF

cat > "$INPUT_DIR/bad_char.fa" <<'EOF'
>bad_char
ACD1EFG
EOF

cat > "$INPUT_DIR/duplicate_id.fa" <<'EOF'
>duplicate first
ACDEFGHIK
>duplicate second
LMNPQRSTV
EOF

gzip -c "$INPUT_DIR/idr_multi.fa" > "$INPUT_DIR/idr_multi.fa.gz"

{
  echo "# pIFCmap v1.2.2 installed-wheel smoke-test report"
  echo
  echo "- run_root: $RUN_ROOT"
  echo "- repo_root: $REPO_ROOT"
  echo "- imported_package: $PACKAGE_PATH"
  echo "- reference_root: $PIFCMAP_REFERENCE_ROOT"
  echo "- pifcmap_executable: $(command -v "$PIFCMAP_BIN")"
  echo "- python_executable: $(command -v "$PYTHON_BIN")"
  echo
  echo "## Cases"
} > "$REPORT"

run_pifcmap() {
  "$PIFCMAP_BIN" "$@"
}

run_case() {
  local name="$1"
  shift
  local out="$LOG_DIR/${name}.stdout.log"
  local err="$LOG_DIR/${name}.stderr.log"
  if run_pifcmap "$@" >"$out" 2>"$err"; then
    record_pass "$name"
  else
    record_fail "$name" "command failed; stderr: $(tail -n 20 "$err" | tr '\n' ' ')"
  fi
}

run_case_in_dir() {
  local name="$1"
  local cwd="$2"
  shift 2
  local out="$LOG_DIR/${name}.stdout.log"
  local err="$LOG_DIR/${name}.stderr.log"
  mkdir -p "$cwd"
  if (cd "$cwd" && run_pifcmap "$@") >"$out" 2>"$err"; then
    record_pass "$name"
  else
    record_fail "$name" "command failed; stderr: $(tail -n 20 "$err" | tr '\n' ' ')"
  fi
}

expect_fail_case() {
  local name="$1"
  local expected="$2"
  shift 2
  local out="$LOG_DIR/${name}.stdout.log"
  local err="$LOG_DIR/${name}.stderr.log"
  if run_pifcmap "$@" >"$out" 2>"$err"; then
    record_fail "$name" "command unexpectedly succeeded"
  fi
  if grep -Fq -- "$expected" "$err"; then
    record_pass "$name"
  else
    record_fail "$name" "expected '$expected' in stderr; observed: $(tail -n 20 "$err" | tr '\n' ' ')"
  fi
}

require_file() {
  local name="$1"
  local path="$2"
  if [[ -s "$path" ]]; then
    record_pass "$name"
  else
    record_fail "$name" "missing or empty file: $path"
  fi
}

require_min_lines() {
  local name="$1"
  local path="$2"
  local min_lines="$3"
  local observed
  observed="$(wc -l < "$path")"
  if [[ "$observed" -ge "$min_lines" ]]; then
    record_pass "$name"
  else
    record_fail "$name" "expected >= $min_lines lines in $path; observed $observed"
  fi
}

require_identical() {
  local name="$1"
  local left="$2"
  local right="$3"
  if cmp -s "$left" "$right"; then
    record_pass "$name"
  else
    record_fail "$name" "files differ: $left vs $right"
  fi
}

run_case "version" --version
if [[ "$(cat "$LOG_DIR/version.stdout.log")" == "pIFCmap 1.2.2" ]]; then
  record_pass "version_exact"
else
  record_fail "version_exact" "unexpected version output: $(cat "$LOG_DIR/version.stdout.log")"
fi
record_pass "installed_package_outside_source_tree"

run_case "ref_install" ref install plant17_v2026.04.23
run_case "ref_check" ref check plant17_v2026.04.23
require_file "reference_install_receipt" "$PIFCMAP_REFERENCE_ROOT/plant17_v2026.04.23/.pifcmap_install_receipt.json"

run_case "idr_global" \
  -i "$INPUT_DIR/idr_multi.fa" \
  -m idr \
  -o "$RUN_ROOT/idr_global" \
  -n 10 \
  -t 2 \
  --prefix idr_global
require_file "idr_global_summary_exists" "$RUN_ROOT/idr_global/idr_global_summary.tsv"
require_min_lines "idr_global_cluster_has_rows" "$RUN_ROOT/idr_global/idr_global_cluster_predictions.tsv" 2
require_file "idr_global_metadata_exists" "$RUN_ROOT/idr_global/idr_global_run_metadata.json"
if grep -Fq -- "overrides the validated default" "$LOG_DIR/idr_global.stderr.log"; then
  record_pass "nondefault_scramble_warning"
else
  record_fail "nondefault_scramble_warning" "expected a warning for -n 10"
fi

if "$PYTHON_BIN" - "$RUN_ROOT/idr_global/idr_global_cluster_predictions.tsv" "$RUN_ROOT/idr_global/idr_global_summary.tsv" "$RUN_ROOT/idr_global/idr_global_run_metadata.json" <<'PY'
import json
import sys
import pandas as pd

clusters = pd.read_csv(sys.argv[1], sep="\t")
summary = pd.read_csv(sys.argv[2], sep="\t")
for query_id, subdf in clusters.groupby("query_id", sort=False):
    expected = subdf.sort_values(["prediction_rank", "species", "nearest_cluster_label"]).iloc[0]
    observed = summary.loc[summary["query_id"].astype(str).eq(str(query_id))].iloc[0]
    assert observed["best_cluster_species"] == expected["species"]
    assert observed["best_cluster_label"] == expected["nearest_cluster_label"]
metadata = json.load(open(sys.argv[3], encoding="utf-8"))
wrapper = metadata["pifcmap_wrapper"]
assert wrapper["input_provenance"]["source_sha256"]
assert wrapper["input_provenance"]["validated_fasta_sha256"]
assert wrapper["reference_provenance"]["reference_manifest_sha256"]
assert wrapper["reference_provenance"]["reference_archive_sha256"]
assert wrapper["runtime_provenance"]["dependency_versions"]["numpy"]
assert wrapper["scientific_parameter_provenance"]["all_scientific_defaults"] is False
PY
then
  record_pass "global_rank1_and_provenance_invariants"
else
  record_fail "global_rank1_and_provenance_invariants" "global rank-1 or provenance assertion failed"
fi

run_case "idr_selected_species" \
  -i "$INPUT_DIR/idr_multi.fa.gz" \
  -m idr \
  -s ARATH,ORYSI \
  -o "$RUN_ROOT/idr_selected_species" \
  -n 10 \
  -t 2 \
  --prefix idr_selected
require_min_lines "idr_selected_cluster_has_rows" "$RUN_ROOT/idr_selected_species/idr_selected_cluster_predictions.tsv" 2

if "$PYTHON_BIN" - "$RUN_ROOT/idr_selected_species/idr_selected_cluster_predictions.tsv" "$RUN_ROOT/idr_selected_species/idr_selected_run_metadata.json" <<'PY'
import json
import sys
import pandas as pd

df = pd.read_csv(sys.argv[1], sep="\t")
assert set(df["species"].astype(str)) == {"arath", "osat_zs97"}
counts = df.groupby(["query_id", "species"]).size()
assert counts.min() >= 1
assert counts.max() <= 3
assert set(df["prediction_rank"].astype(int)) <= {1, 2, 3}
metadata = json.load(open(sys.argv[2], encoding="utf-8"))["pifcmap_wrapper"]
assert metadata["selected_species"] == "arath,osat_zs97"
assert metadata["cluster_scope_public"] == "selected"
PY
then
  record_pass "selected_species_top3_per_species_semantics"
else
  record_fail "selected_species_top3_per_species_semantics" "selected-species output invariant failed"
fi

require_identical \
  "global_selected_pifc_candidates_identical" \
  "$RUN_ROOT/idr_global/idr_global_pifc_candidates.tsv" \
  "$RUN_ROOT/idr_selected_species/idr_selected_pifc_candidates.tsv"
require_identical \
  "global_selected_pifc_calls_identical" \
  "$RUN_ROOT/idr_global/idr_global_pifc_calls.tsv" \
  "$RUN_ROOT/idr_selected_species/idr_selected_pifc_calls.tsv"

run_case "idr_threads_1" \
  -i "$INPUT_DIR/idr_multi.fa" -m idr -o "$RUN_ROOT/idr_threads_1" -n 10 -t 1 --prefix thread1
run_case "idr_threads_2" \
  -i "$INPUT_DIR/idr_multi.fa" -m idr -o "$RUN_ROOT/idr_threads_2" -n 10 -t 2 --prefix thread2
for suffix in cluster_predictions.tsv summary.tsv pifc_candidates.tsv pifc_calls.tsv; do
  require_identical \
    "thread_determinism_${suffix}" \
    "$RUN_ROOT/idr_threads_1/thread1_${suffix}" \
    "$RUN_ROOT/idr_threads_2/thread2_${suffix}"
done

run_case "idr_raw_sequence" \
  -i KKKKKKKKKKDDDDDDDDDDSSSSSSSSSSGGGGGGGGGG \
  -m idr -o "$RUN_ROOT/idr_raw_sequence" -n 10 -t 2 --prefix idr_raw
require_min_lines "idr_raw_summary_has_row" "$RUN_ROOT/idr_raw_sequence/idr_raw_summary.tsv" 2

run_case_in_dir "idr_default_output_current_directory" "$RUN_ROOT/default_output_cwd" \
  -i "$INPUT_DIR/idr_multi.fa" -m idr -n 10 -t 2 --prefix cwd_default
require_min_lines "idr_default_output_summary_has_row" "$RUN_ROOT/default_output_cwd/cwd_default_summary.tsv" 2

run_case "idr_default_100000_scrambles" \
  -i KKKKKKKKKKDDDDDDDDDDSSSSSSSSSSGGGGGGGGGG \
  -m idr -o "$RUN_ROOT/idr_default_100000" -t 2 --prefix idr_default100k
require_min_lines "idr_default_100000_summary_has_row" "$RUN_ROOT/idr_default_100000/idr_default100k_summary.tsv" 2
if "$PYTHON_BIN" - "$RUN_ROOT/idr_default_100000/idr_default100k_run_metadata.json" <<'PY'
import json
import sys
metadata = json.load(open(sys.argv[1], encoding="utf-8"))["pifcmap_wrapper"]
assert metadata["num_scrambles"] == 100000
assert metadata["pifc_cutoff"] == 0.85
assert metadata["scientific_parameter_provenance"]["all_scientific_defaults"] is True
PY
then
  record_pass "validated_defaults_recorded"
else
  record_fail "validated_defaults_recorded" "default scientific parameter metadata is incorrect"
fi

run_case "protein_global" \
  -i "$INPUT_DIR/protein_multi.fa" -o "$RUN_ROOT/protein_global" -n 10 -t 2 --prefix protein_global
require_file "protein_summary_exists" "$RUN_ROOT/protein_global/protein_global_summary.tsv"
require_file "protein_mobidb_qc_exists" "$RUN_ROOT/protein_global/derived_idrs/derived_idr_qc_summary.tsv"

run_case "mutation_success_raw_idr" \
  -im KKKKKKKKKKDDDDDDDDDDSSSSSSSSSSGGGGGGGGGG \
  -m idr -o "$RUN_ROOT/mutation_success" -n 10 -t 2 -k 2 --prefix mut_success
require_min_lines "mutation_success_report_has_rows" "$RUN_ROOT/mutation_success/mut_success_mutation_report.tsv" 2
require_file "mutation_success_fasta_exists" "$RUN_ROOT/mutation_success/mut_success_mutants.fasta"
if grep -Fq -- '"generated_mutant_n": 2' "$RUN_ROOT/mutation_success/mut_success_mutation_run_metadata.json"; then
  record_pass "mutation_success_metadata_generated_n"
else
  record_fail "mutation_success_metadata_generated_n" "metadata does not report generated_mutant_n = 2"
fi

run_case "mutation_no_mutants_expected_empty" \
  -im "$INPUT_DIR/no_mutable_idr.fa" -m idr -o "$RUN_ROOT/mutation_no_mutants" -n 10 -t 2 -k 2 --prefix mut_empty
require_file "mutation_empty_report_header_exists" "$RUN_ROOT/mutation_no_mutants/mut_empty_mutation_report.tsv"
if grep -Fq -- '"status": "no_mutants_generated"' "$RUN_ROOT/mutation_no_mutants/mut_empty_mutation_run_metadata.json"; then
  record_pass "mutation_empty_metadata_status"
else
  record_fail "mutation_empty_metadata_status" "metadata does not report no_mutants_generated"
fi

expect_fail_case "bad_no_header" "sequence data appears before the first FASTA header" \
  -i "$INPUT_DIR/bad_no_header.fa" -m idr -o "$RUN_ROOT/bad_no_header"
expect_fail_case "bad_stop" "unsupported amino-acid character(s): *" \
  -i "$INPUT_DIR/bad_stop.fa" -m idr -o "$RUN_ROOT/bad_stop"
expect_fail_case "bad_char" "unsupported amino-acid character(s): 1" \
  -i "$INPUT_DIR/bad_char.fa" -m idr -o "$RUN_ROOT/bad_char"
expect_fail_case "duplicate_id" "duplicate record identifier" \
  -i "$INPUT_DIR/duplicate_id.fa" -m idr -o "$RUN_ROOT/duplicate_id"
expect_fail_case "unsafe_prefix" "single safe filename component" \
  -i "$INPUT_DIR/idr_multi.fa" -m idr --prefix ../escape -o "$RUN_ROOT/unsafe_prefix"
expect_fail_case "reserved_prefix" "is reserved" \
  -i "$INPUT_DIR/idr_multi.fa" -m idr --prefix stage09_user -o "$RUN_ROOT/reserved_prefix"
expect_fail_case "invalid_selected_species" "Unknown --selected-species entries" \
  -i "$INPUT_DIR/idr_multi.fa" -m idr -s osat_ir64 -o "$RUN_ROOT/bad_species"
expect_fail_case "empty_selected_species" "at least one Plant17 species" \
  -i "$INPUT_DIR/idr_multi.fa" -m idr -s "," -o "$RUN_ROOT/empty_species"
expect_fail_case "mutation_missing_k" "requires -k/--mutants" \
  -im "$INPUT_DIR/idr_multi.fa" -m idr -o "$RUN_ROOT/mutation_missing_k"
expect_fail_case "prediction_rejects_k" "only valid with -im" \
  -i "$INPUT_DIR/idr_multi.fa" -m idr -k 2 -o "$RUN_ROOT/predict_with_k"
expect_fail_case "mutation_rejects_min_cluster_score" "not supported in mutation mode" \
  -im "$INPUT_DIR/idr_multi.fa" -m idr -k 1 -c 0.5 -o "$RUN_ROOT/mutation_with_c"
expect_fail_case "missing_fasta_path" "Input FASTA file not found" \
  -i "$INPUT_DIR/missing.fa" -m idr -o "$RUN_ROOT/missing_path"

run_case "stale_seed" \
  -i "$INPUT_DIR/idr_multi.fa" -m idr -o "$RUN_ROOT/stale_rerun" -n 10 -t 2 --prefix stale
expect_fail_case "stale_failed_rerun" "duplicate record identifier" \
  -i "$INPUT_DIR/duplicate_id.fa" -m idr -o "$RUN_ROOT/stale_rerun" -n 10 -t 2 --prefix stale
for stale_path in \
  "$RUN_ROOT/stale_rerun/stale_cluster_predictions.tsv" \
  "$RUN_ROOT/stale_rerun/stale_summary.tsv" \
  "$RUN_ROOT/stale_rerun/stale_pifc_candidates.tsv" \
  "$RUN_ROOT/stale_rerun/stale_pifc_calls.tsv" \
  "$RUN_ROOT/stale_rerun/stale_run_metadata.json" \
  "$RUN_ROOT/stale_rerun/stage09_user_cluster_predictions.tsv" \
  "$RUN_ROOT/stale_rerun/stage09_user_summary.tsv" \
  "$RUN_ROOT/stale_rerun/run_metadata.json"; do
  if [[ -e "$stale_path" || -L "$stale_path" ]]; then
    record_fail "failed_rerun_clears_stale_outputs" "stale output survived: $stale_path"
  fi
done
record_pass "failed_rerun_clears_stale_outputs"

{
  echo
  echo "## Result"
  echo
  echo "All installed-wheel smoke tests passed."
} >> "$REPORT"

echo "Smoke test report: $REPORT"
