#!/usr/bin/env bash
# Full end-to-end reproduction script for PC-090475 (BB90 depth-7 circuit distance)
# Author: Qingyun Qian
# License: Apache-2.0
#
# Environment variables (optional):
#   CADICAL   Path to CaDiCaL 2.1.2+ binary supporting --lrat=true (default: cadical)
#   JOBS      Number of parallel SAT/LRAT workers (default: 4)
#   DEM_THREADS OpenMP threads for exact 6-cycle DEM distance certifier (default: 4)
#   WORKDIR   Scratch directory for emitted CNFs and LRAT logs (default: ./repro_tmp)
#   KEEP_LRAT Set to 1 to keep regenerated text LRAT proofs (~8 GiB) (default: 0)
set -euo pipefail

CADICAL="${CADICAL:-cadical}"
JOBS="${JOBS:-4}"
DEM_THREADS="${DEM_THREADS:-4}"
WORKDIR="${WORKDIR:-./repro_tmp}"
KEEP_LRAT="${KEEP_LRAT:-0}"

mkdir -p "$WORKDIR/cnfs" "$WORKDIR/lrats" "$WORKDIR/bin"

echo "=== STEP 1: Standalone Python 3 stdlib verification & deterministic 48-CNF emission ==="
python3 verify_all.py --check-len4 --emit-cnfs "$WORKDIR/cnfs"

echo ""
echo "=== STEP 2: Compile standalone C++20 verifiers (enum_log, check_lrat, bb90_dem) ==="
g++ -O3 -std=c++20 -o "$WORKDIR/bin/enum_log" enum_log.cpp
g++ -O3 -std=c++20 -o "$WORKDIR/bin/check_lrat" check_lrat.cpp
g++ -O3 -std=c++20 -fopenmp -o "$WORKDIR/bin/bb90_dem" bb90_dem.cpp

echo ""
echo "=== STEP 3: Exhaustive low-weight logical enumeration (w <= 11) ==="
"$WORKDIR/bin/enum_log" words.txt

echo ""
echo "=== STEP 4: Exact 6-cycle circuit-level DEM calibrations & witness checks ==="
"$WORKDIR/bin/bb90_dem" bb72-ibm 6 1 "$DEM_THREADS"
"$WORKDIR/bin/bb90_dem" ibm 8 1 "$DEM_THREADS"
"$WORKDIR/bin/bb90_dem" cgp 9 1 "$DEM_THREADS"
"$WORKDIR/bin/bb90_dem" sched_aperiodic_w7.json 8 1 "$DEM_THREADS" --dump
for idx in 1 5 6 8; do
    "$WORKDIR/bin/bb90_dem" "nonvac_schedules.json:inv_class${idx}" 9 0 "$DEM_THREADS"
done

echo ""
echo "=== STEP 5: Solve & LRAT-verify all 48 theorem CNFs (JOBS=$JOBS) ==="
python3 - "$CADICAL" "$WORKDIR" "$JOBS" "$KEEP_LRAT" << 'PY'
import pathlib, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed

cadical, workdir, jobs, keep_lrat = sys.argv[1], pathlib.Path(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
checker = str(workdir / "bin" / "check_lrat")
cnfs = sorted((workdir / "cnfs").glob("*.cnf"))
assert len(cnfs) == 48, f"Expected 48 CNFs, found {len(cnfs)}"

def solve_and_check(cnf_path: pathlib.Path):
    name = cnf_path.stem
    lrat_path = workdir / "lrats" / f"{name}.lrat"
    t0 = time.time()
    p_sat = subprocess.run(
        [cadical, "-n", "--stabilizeonly=true", "--lrat=true", "--binary=false", str(cnf_path), str(lrat_path)],
        capture_output=True, text=True
    )
    dt_sat = time.time() - t0
    if p_sat.returncode != 20:
        raise RuntimeError(f"{name}: CaDiCaL returned {p_sat.returncode} (expected 20 UNSAT)")
    sz_mb = lrat_path.stat().st_size / (1024 * 1024)
    t1 = time.time()
    p_chk = subprocess.run([checker, str(cnf_path), str(lrat_path)], capture_output=True, text=True)
    dt_chk = time.time() - t1
    if p_chk.returncode != 0:
        raise RuntimeError(f"{name}: check_lrat FAILED: {p_chk.stderr.strip()}")
    if not keep_lrat and name != "thm_trans_9":
        lrat_path.unlink(missing_ok=True)
    return name, dt_sat, dt_chk, sz_mb, p_chk.stdout.strip()

results = {}
with ThreadPoolExecutor(max_workers=jobs) as ex:
    futs = [ex.submit(solve_and_check, p) for p in cnfs]
    for fut in as_completed(futs):
        name, dt_sat, dt_chk, sz_mb, msg = fut.result()
        results[name] = (dt_sat, dt_chk, sz_mb, msg)

tot_mb = 0.0
for name in sorted(results):
    dt_sat, dt_chk, sz_mb, msg = results[name]
    tot_mb += sz_mb
    print(f"  [{name:18s}] solve={dt_sat:6.2f}s check={dt_chk:5.2f}s ({sz_mb:6.1f} MB) | {msg}")

print(f"TOTAL VERIFIED: {len(results)}/48 LRAT proofs passed (total LRAT size={tot_mb:.1f} MB)")

# Negative control: truncate last line of thm_trans_9.lrat and confirm check_lrat REJECTS it!
lrat_ref = workdir / "lrats" / "thm_trans_9.lrat"
trunc_ref = workdir / "lrats" / "thm_trans_9_trunc.lrat"
lines = lrat_ref.read_text().splitlines()
trunc_ref.write_text("\n".join(lines[:-1]) + "\n")
p_neg = subprocess.run([checker, str(workdir / "cnfs" / "thm_trans_9.cnf"), str(trunc_ref)], capture_output=True, text=True)
assert p_neg.returncode != 0, "Negative control MUST fail!"
print(f"NEGATIVE CONTROL (truncated LRAT): rc={p_neg.returncode} | {p_neg.stderr.strip()}")
if not keep_lrat:
    lrat_ref.unlink(missing_ok=True)
    trunc_ref.unlink(missing_ok=True)
PY

echo ""
echo "ALL REPRODUCTION & VERIFICATION STAGES PASSED!"
