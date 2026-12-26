#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-8}"
export MKL_NUM_THREADS=1

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MODE="${1:-verify}"

run_check() {
    local target="$1"
    python3 "$target/src/audit_and_certify.py" --repo "$target"
}

if [[ "$MODE" == "verify" ]]; then
    run_check "$REPO_DIR"
    exit 0
fi

if [[ "$MODE" != "--tamper" ]]; then
    echo "Usage: bash verify.sh [--tamper]" >&2
    exit 2
fi

# 16 independent tamper tests on isolated temporary copies of the repo.
TMP_ROOT="$(mktemp -d "${TMPDIR:-/tmp}/pc204_tamper.XXXXXX")"
trap 'rm -rf "$TMP_ROOT"' EXIT

PASSED=0
TOTAL=16

expect_fail() {
    local idx="$1"
    local label="$2"
    local work="$TMP_ROOT/t${idx}"
    mkdir -p "$work"
    cp -a "$REPO_DIR/archive" "$REPO_DIR/data" "$REPO_DIR/src" "$work/"
    shift 2
    "$@" "$work"
    if PYTHONDONTWRITEBYTECODE=1 python3 "$work/src/audit_and_certify.py" --repo "$work" >/dev/null 2>&1; then
        echo "TAMPER_FAIL [$idx/$TOTAL] $label (unexpectedly passed)" >&2
        exit 1
    else
        PASSED=$((PASSED + 1))
        echo "TAMPER_REJECTED [$idx/$TOTAL] $label"
    fi
}

t1() { python3 -c "import pathlib,json; p=pathlib.Path('$1/data/archive_manifest.json'); d=json.loads(p.read_text()); d['archive_files']['solve.cpp']['sha256']='0'*64; p.write_text(json.dumps(d))"; }
t2() { python3 -c "import pathlib; p=pathlib.Path('$1/archive/results_0.json.gz'); b=bytearray(p.read_bytes()); b[-1]^=1; p.write_bytes(bytes(b))"; }
t3() { rm -f "$1/archive/results_3.json.gz"; }
t4() { python3 -c "import pathlib,json; p=pathlib.Path('$1/data/audit_summary.json'); d=json.loads(p.read_text()); d['total_rows']=32767; p.write_text(json.dumps(d))"; }
t5() { python3 -c "import pathlib,json; p=pathlib.Path('$1/data/audit_summary.json'); d=json.loads(p.read_text()); d['diagnostic_sign_audit']['D_pos']+=1; p.write_text(json.dumps(d))"; }
t6() { python3 -c "import pathlib,json; p=pathlib.Path('$1/data/audit_summary.json'); d=json.loads(p.read_text()); d['separability_ratio_z_corr_over_z_sep']['zero_range_limit']=1.5; p.write_text(json.dumps(d))"; }
t7() { python3 -c "import pathlib,json; p=pathlib.Path('$1/data/theorems_exact.json'); d=json.loads(p.read_text()); d['theorem1']['zero_range_separability_ratio']='4/3'; p.write_text(json.dumps(d))"; }
t8() { python3 -c "import pathlib,json; p=pathlib.Path('$1/data/theorems_exact.json'); d=json.loads(p.read_text()); d['theorem2']['zero_range_rank_3x3']=3; p.write_text(json.dumps(d))"; }
t9() { python3 -c "import pathlib,json; p=pathlib.Path('$1/data/theorems_exact.json'); d=json.loads(p.read_text()); d['theorem2']['c3_det_scaling_exp_015_to_030']=2.0; p.write_text(json.dumps(d))"; }
t10() { python3 -c "import pathlib,json; p=pathlib.Path('$1/data/literature_audit.json'); d=json.loads(p.read_text()); d['ksw_r0_pds_rg_invariance']='nonzero'; p.write_text(json.dumps(d))"; }
t11() { python3 -c "import pathlib,json; p=pathlib.Path('$1/data/literature_audit.json'); d=json.loads(p.read_text()); d['ere_max_kappa_gap_MeV']=0.01; p.write_text(json.dumps(d))"; }
t12() { python3 -c "import pathlib,json; p=pathlib.Path('$1/data/literature_audit.json'); d=json.loads(p.read_text()); d['ksw_max_nlo_over_lo_I1']=0.1; p.write_text(json.dumps(d))"; }
t13() { python3 -c "import pathlib; p=pathlib.Path('$1/src/solve_fixed.cpp'); p.write_text(p.read_text().replace('0.06 * rp.c','0.07 * rp.c'))"; }
t14() { python3 -c "import pathlib; p=pathlib.Path('$1/src/solve_fixed.cpp'); p.write_text(p.read_text().replace('0.5 * b2 + r02','0.6 * b2 + r02'))"; }
t15() { python3 -c "import pathlib,json; p=pathlib.Path('$1/data/theorems_exact.json'); d=json.loads(p.read_text()); d['theorem1']['rescaling_zero_formula']='sqrt(q^2/(3*(p-q)))'; p.write_text(json.dumps(d))"; }
t16() { python3 -c "import pathlib,json; p=pathlib.Path('$1/data/theorems_exact.json'); d=json.loads(p.read_text()); d['theorem2']['correlated_basis_scan'][2]['unweighted_raw_2pt']['endpoints_optimal']=True; p.write_text(json.dumps(d))"; }

expect_fail 1 "corrupted_manifest_sha256" t1
expect_fail 2 "bitflip_results_0_gz" t2
expect_fail 3 "missing_results_3_gz" t3
expect_fail 4 "wrong_total_rows" t4
expect_fail 5 "wrong_D_pos_count" t5
expect_fail 6 "wrong_zero_range_sep_limit" t6
expect_fail 7 "corrupted_thm1_ratio_string" t7
expect_fail 8 "wrong_thm2_zero_range_rank" t8
expect_fail 9 "wrong_thm2_scaling_exponent" t9
expect_fail 10 "wrong_ksw_rg_invariance" t10
expect_fail 11 "wrong_ere_kappa_gap" t11
expect_fail 12 "wrong_ksw_nlo_lo_breakdown" t12
expect_fail 13 "perturbed_nuisance_slope_in_cpp" t13
expect_fail 14 "perturbed_correlated_eigenvalue_in_cpp" t14
expect_fail 15 "wrong_thm1_sqrt_rescaling_formula" t15
expect_fail 16 "false_thm2_unweighted_endpoint_optimality" t16

echo "TAMPER_TESTS_REJECTED=${PASSED}/${TOTAL}"
