"""Offline verification. Quick mode checks the input, witness and finite case split."""
import argparse
from math import comb
import os
from pathlib import Path
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parent


def run(cmd, work):
    result = subprocess.run(cmd, cwd=work, check=True, text=True, stdout=subprocess.PIPE)
    print(result.stdout, end="", flush=True)
    return result.stdout.splitlines()


def check_rows(sector, lines):
    expected = {(4, "L")} | {(s, o) for s in range(5,10) for o in "LR"}
    totals = [0]*4
    for row in lines:
        c, b, size, side, count, dim, matches, attempted, hits, boundary = row.split()
        s = int(size)
        expected.remove((s, side))
        systems = comb(18,s)*comb(12 if s == 9 else 18, 4 if s == 4 else 3)
        assert c == sector and b == "27" and int(count) == systems
        assert int(hits) == 0 and 0 <= int(dim) < 48
        assert 0 <= int(matches) <= int(attempted) and 0 <= int(boundary) <= int(attempted)
        for i, value in enumerate([count, matches, attempted, boundary]):
            totals[i] += int(value)
    assert not expected
    if sector == "Z":
        assert totals[3] > 0
    print(sector, "systems", totals[0], "active matches", totals[1],
          "assignments", totals[2], "weight-28 occurrences", totals[3], flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true", help="omit the exhaustive stage")
    parser.add_argument("--compare-source", action="store_true", help="also compare pinned online files")
    parser.add_argument("--sector", choices=("X", "Z"), help="restrict the exhaustive stage")
    args = parser.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", "8")
    with tempfile.TemporaryDirectory() as d:
        work = Path(d)
        for task in ("reconstruct", "instance", "audit", "coverage"):
            cmd = [sys.executable, "-IS", str(ROOT/(task+".py"))]
            if task in ("instance", "audit"):
                cmd.append("648")
            if task == "instance" and args.compare_source:
                cmd.append("--compare-source")
            run(cmd, work)
        if args.quick:
            print("Quick checks only. No exhaustive lower bound.")
            return
        exe = str(work/"verify")
        run([os.environ.get("CXX", "g++"), "-O3", "-std=c++20", "-fopenmp", "-Wall",
             "-Wextra", "-march=native", str(ROOT/"verify.cpp"), "-o", exe], work)
        for c in args.sector or "XZ":
            lines = run([exe, "graph648.txt", c], work)
            assert lines[-1] == "PASS: no nontrivial logical of weight at most 27 in sector "+c
            check_rows(c,lines[1:-1])
        if not args.sector:
            print("PASS: d_X >= 28, d_Z = 28, d = 28")


if __name__ == "__main__":
    main()
