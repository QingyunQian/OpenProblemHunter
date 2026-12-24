#!/usr/bin/env python3
"""End-to-end standalone verifier for PC-090682 (2D square-lattice t-J phase separation, J/t >= 15/4 = 3.75).

Compiles and runs three independent C++20 verifiers:
  1. verify_heis : exact integer (unsigned __int128) Collatz-Wielandt verifier for all 22
                   static Heisenberg bounds (4x6 torus, L=12 periodic ladder, L=12 ladder
                   with staggered field, 2x2 corner with staggered field, L=16 1D chain).
  2. verify_am   : strict IEEE-754 FE_UPWARD interval verifier for the 6x6 open-rectangle
                   boundary-chessboard lower bound a_m >= 1.167579 (all L = 4(m+1) >= 12).
  3. verify_4x3  : strict IEEE-754 FE_UPWARD interval verifier for the full 4x3 (12-site)
                   t-J cluster certificate (all n_e = 0..12, all C_{2v} irreps and spin-flip
                   sectors, explicit discrete move budgets, exact torus telescoping, and
                   Cholesky + Gershgorin residual certification R = B - L L^T > 0).

Usage:
  python3 verify_all.py [--threads N]
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import lzma
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CERTS = ROOT / "certs"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_cmd(cmd: list[str], env: dict[str, str] | None = None, label: str = "") -> tuple[float, str]:
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, env=env, text=True, capture_output=True)
    dt = time.perf_counter() - t0
    if proc.returncode != 0:
        sys.stderr.write(f"[FAIL] {label}: exit={proc.returncode}\n")
        if proc.stdout:
            sys.stderr.write(proc.stdout + "\n")
        if proc.stderr:
            sys.stderr.write(proc.stderr + "\n")
        sys.exit(proc.returncode)
    return dt, proc.stdout


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--threads", type=int, default=min(16, os.cpu_count() or 1))
    parser.add_argument("--cxx", type=str, default=os.environ.get("CXX", "g++"))
    args = parser.parse_args()

    t_total0 = time.perf_counter()
    cxx = shutil.which(args.cxx)
    if not cxx:
        sys.exit(f"C++ compiler not found: {args.cxx}")

    cw_gz = CERTS / "heis_cw_certs.bin.gz"
    lf_gz = CERTS / "ladf12_d1to12.bin.gz"
    am_xz = CERTS / "am_6x6_state.bin.xz"
    w_txt = CERTS / "win_4x3_cert.txt"
    for p in (cw_gz, lf_gz, am_xz, w_txt):
        if not p.is_file():
            sys.exit(f"Missing certificate file: {p}")

    print("=== PC-090682 Standalone Verification (J/t >= 15/4 = 3.75) ===")
    print(f"Compiler: {cxx}")
    print(f"Threads:  {args.threads}")
    print("Certificate SHA-256:")
    for p in (cw_gz, lf_gz, am_xz, w_txt):
        print(f"  {p.name:24s} {p.stat().st_size:10d} bytes  {sha256_file(p)}")

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(args.threads)

    with tempfile.TemporaryDirectory(prefix="pc90682_verify_") as td:
        tmp = Path(td)
        cw_bin = tmp / "heis_cw_certs.bin"
        lf_bin = tmp / "ladf12_d1to12.bin"
        am_bin = tmp / "am_6x6_state.bin"
        t0 = time.perf_counter()
        cw_bin.write_bytes(gzip.decompress(cw_gz.read_bytes()))
        lf_bin.write_bytes(gzip.decompress(lf_gz.read_bytes()))
        am_bin.write_bytes(lzma.decompress(am_xz.read_bytes()))
        print(f"\n[0/4] Decompressed certificates in {time.perf_counter() - t0:.2f}s")

        # Compile all three standalone verifiers with strict IEEE-754 flags (no FMA contraction!)
        bin_heis = tmp / "verify_heis"
        bin_am = tmp / "verify_am"
        bin_4x3 = tmp / "verify_4x3"
        t_c0 = time.perf_counter()
        run_cmd([cxx, "-O3", "-std=c++20", str(ROOT / "verify_heis.cpp"), "-o", str(bin_heis)], label="compile verify_heis")
        run_cmd([cxx, "-O3", "-std=c++20", "-fopenmp", "-frounding-math", "-fno-fast-math", "-ffp-contract=off",
                 str(ROOT / "verify_am.cpp"), "-o", str(bin_am)], label="compile verify_am")
        run_cmd([cxx, "-O3", "-std=c++20", "-fopenmp", "-frounding-math", "-fno-fast-math", "-ffp-contract=off",
                 str(ROOT / "verify_4x3.cpp"), "-o", str(bin_4x3)], label="compile verify_4x3")
        print(f"[1/4] Compiled verifiers in {time.perf_counter() - t_c0:.2f}s")

        # 1. Exact integer CW verification (including full 2^24 closure of LadF12!)
        dt_h, out_h = run_cmd([str(bin_heis), str(cw_bin), str(lf_bin)], env=env, label="verify_heis")
        print(f"\n[2/4] verify_heis PASSED in {dt_h:.2f}s")
        print(out_h.rstrip())

        # 2. Strict FE_UPWARD 6x6 a_m verification
        dt_a, out_a = run_cmd([str(bin_am), str(cw_bin), str(am_bin)], env=env, label="verify_am")
        print(f"\n[3/4] verify_am PASSED in {dt_a:.2f}s")
        print(out_a.rstrip())
        m_am = re.search(r"CERTIFIED: a_m >= ([0-9.]+)", out_a)
        if not m_am:
            sys.exit("Could not parse certified a_m lower bound!")
        am_val = float(m_am.group(1))
        am_num, am_den = 1167579, 1000000
        if am_val < am_num / am_den:
            sys.exit(f"Certified a_m={am_val} < required {am_num}/{am_den}!")

        # 3. Strict FE_UPWARD 4x3 full-cluster verification
        dt_w, out_w = run_cmd([str(bin_4x3), str(cw_bin), str(w_txt), str(am_num), str(am_den)],
                              env=env, label="verify_4x3")
        print(f"\n[4/4] verify_4x3 PASSED in {dt_w:.2f}s")
        print(out_w.rstrip())

    total = time.perf_counter() - t_total0
    print(f"\n=== ALL CHECKS PASSED in {total:.2f}s (J/t >= 15/4 = 3.75, a_m >= {am_num}/{am_den}) ===")


if __name__ == "__main__":
    main()
