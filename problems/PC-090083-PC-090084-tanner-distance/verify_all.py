"""Offline reproduction driver. The exhaustive stage requires a C++20 compiler."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parent
LIMITS = {432: {"X": 28, "Z": 29}, 468: {"X": 30, "Z": 28}}


def run(cmd, work):
    result = subprocess.run(cmd, cwd=work, check=True, text=True, stdout=subprocess.PIPE)
    print(result.stdout, end="", flush=True)
    return result.stdout.splitlines()


def check_rows(n, lines, systems):
    assert lines[-1] == "PASS: no nontrivial logical within the stated sector bounds"
    expected = {(c, s, side) for c, b in LIMITS[n].items()
                for s in range(4, b//3+1) for side in ("L" if s == 4 else "LR")}
    totals = {c: [0, 0, 0, 0] for c in "XZ"}
    for row in lines[1:-1]:
        c, b, size, side, count, dim, matches, attempted, hits, boundary = row.split()
        s = int(size)
        expected.remove((c, s, side))
        assert int(b) == LIMITS[n][c] and int(count) == systems[s]
        assert int(hits) == 0 and int(dim) < 48
        assert 0 <= int(matches) <= int(attempted) and 0 <= int(boundary) <= int(attempted)
        for i, value in enumerate([count, matches, attempted, boundary]):
            totals[c][i] += int(value)
    assert not expected
    for c, (count, matches, attempted, boundary) in totals.items():
        assert boundary > 0
        print(n, c, "systems", count, "active matches", matches, "assignments", attempted,
              "next-weight occurrences", boundary, "distance", LIMITS[n][c]+1, flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true", help="input, upper bounds and coverage only")
    parser.add_argument("--compare-source", action="store_true", help="compare to the pinned online inputs")
    parser.add_argument("--length", type=int, choices=LIMITS, help="verify just one length")
    args = parser.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", "8")
    with tempfile.TemporaryDirectory() as d:
        work = Path(d)
        exe = str(work/"verify")
        if not args.quick:
            run([os.environ.get("CXX", "g++"), "-O3", "-std=c++20", "-fopenmp", "-Wall",
                 "-Wextra", "-march=native", str(ROOT/"verify.cpp"), "-o", exe], work)
        for name in ("Z432.txt", "X468.txt"):
            shutil.copyfile(ROOT/name, work/name)
        for n in ([args.length] if args.length else LIMITS):
            systems = {}
            for task in ("reconstruct", "instance", "audit", "coverage"):
                cmd = [sys.executable, "-IS", str(ROOT/(task+".py")), str(n)]
                if task == "instance" and args.compare_source:
                    cmd.append("--compare-source")
                lines = run(cmd, work)
                if task == "coverage":
                    for row in lines[:-1]:
                        words = row.split()
                        systems[int(words[2])] = int(words[8])
            if args.quick:
                print(n, "quick checks passed. Lower-bound enumeration omitted.", flush=True)
            else:
                check_rows(n, run([exe, f"graph{n}.txt"], work), systems)
                print(n, "overall distance", min(LIMITS[n].values())+1, flush=True)


if __name__ == "__main__":
    main()
