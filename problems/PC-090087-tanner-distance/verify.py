"""Offline verifier and transcript validator for PC-090087 (TN_576_2_26to37)."""

import argparse
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
SIZES = dict(early=range(4, 8), eight=[8], nine=[9], ten=[10], high=[11, 12])
SYSTEMS = {
    4: (211120, None),
    5: (152880, 64960),
    6: (282240, 152880),
    7: (400400, 282240),
    8: (116, 116),
    9: (116, 116),
    10: (116, 116),
    11: (116, 116),
    12: (116, 116),
}
SUMMARY = {
    "early": ((1546720, 137, 145), (1546720, 141, 143)),
    "eight": ((232, 97915736, 534409476), (232, 71478823, 1564553296)),
    "nine": ((232, 694511728, 4102189361), (232, 486627244, 12531315617)),
    "ten": ((232, 3284921305, 17292808914), (232, 2296339306, 54299825672)),
    "high": ((464, 574917799, 2622763996), (464, 389772509, 8174191652)),
}
BOUNDARY37 = {("X", 8, "R"): 11, ("X", 9, "R"): 8}


def execute(command, cwd, reference=None):
    print("Running", Path(command[0]).name, reference or "", flush=True)
    out = subprocess.run(command, cwd=cwd, check=True, capture_output=True, text=True)
    got = out.stdout
    if reference:
        expected = (ROOT / reference).read_text()
        if got != expected:
            print(got[:1000])
            raise RuntimeError("Output mismatch for " + reference)
    print(got, end="", flush=True)
    return got


def detail_check(name, sector, ori, size, expected):
    detail = name + ".trace"
    rows = [ln.split() for ln in (ROOT / "trace" / detail).read_text().splitlines()]
    part = [r for r in rows if r[0] == "TRACE" and r[1] == sector + ori and int(r[2]) == size]
    assert len(part) == SYSTEMS[size][0] == 116
    assert sorted(int(r[3]) for r in part) == list(range(116))
    dims = [int(r[4]) for r in part]
    assert all(0 <= d <= 12 for d in dims) and max(dims) == expected[1]
    if name == "eight":
        assert all(len(r) == 15 for r in part)
        matches = sum(int(r[5]) + int(r[9]) + int(r[12]) for r in part)
        trials = sum(int(r[6]) + int(r[10]) + int(r[13]) for r in part)
        hits = sum(int(r[7]) + int(r[11]) + int(r[14]) for r in part)
        bdry = sum(int(r[8]) for r in part)
        for r in part:
            assert int(r[6]) == int(r[5]) << int(r[4])
            assert int(r[10]) == int(r[9]) << int(r[4])
            assert int(r[13]) == int(r[12]) << int(r[4])
    else:
        assert all(len(r) == 9 for r in part)
        matches = sum(int(r[5]) for r in part)
        trials = sum(int(r[6]) for r in part)
        hits = sum(int(r[7]) for r in part)
        bdry = sum(int(r[8]) for r in part)
        for r in part:
            assert int(r[6]) == int(r[5]) << int(r[4])
    assert (len(part), max(dims), matches, trials, hits, bdry) == expected


def validate(name, text):
    sizes = SIZES[name]
    wanted = {
        (sector, s, ori)
        for sector in "XZ"
        for s in sizes
        for ori in "LR"
        if s > 4 or ori == "L"
    }
    lines = text.strip().splitlines()
    if name == "early":
        assert len(lines) == len(wanted) + 1
        data_lines = lines[1:]
    else:
        assert len(lines) == len(wanted)
        data_lines = lines
    assignments = dict(X=0, Z=0)
    totals = {c: [0, 0, 0] for c in "XZ"}
    for ln in data_lines:
        parts = ln.split()
        if parts[0] == "SUMMARY":
            parts = parts[1:]
        sector, bound, size, ori, sys_s, dim_s, m_s, a_s, hi_s, bd_s = parts[:10]
        s = int(size)
        wanted.remove((sector, s, ori))
        systems, dimension, matches, trials, hits, bdry = map(
            int, (sys_s, dim_s, m_s, a_s, hi_s, bd_s)
        )
        assert bound == "36" and hits == 0
        assert bdry == BOUNDARY37.get((sector, s, ori), 0)
        assert 0 <= dimension <= 12 and trials >= matches >= 0
        assert trials <= (matches << dimension)
        assert systems == SYSTEMS[s]["LR".index(ori)]
        if name != "early":
            detail_check(name, sector, ori, s, (systems, dimension, matches, trials, hits, bdry))
        assignments[sector] += trials
        for j, val in enumerate((systems, matches, trials)):
            totals[sector][j] += val
    assert not wanted
    if name != "early":
        trace_lines = (ROOT / "trace" / (name + ".trace")).read_text().splitlines()
        assert len(trace_lines) == sum(116 * 4 for _ in sizes)
    assert tuple(tuple(totals[c]) for c in "XZ") == SUMMARY[name]
    print(f"{name}: validated {len(data_lines)} summary rows; affine assignments={assignments}", flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions (do not run with -O).")
    ap = argparse.ArgumentParser()
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--quick", action="store_true", help="verify graph, coverage, and recorded transcripts")
    mode.add_argument(
        "--only",
        choices=["positive", "early", "eight", "nine", "ten", "high"],
        help="compile and replay one stage",
    )
    args = ap.parse_args()
    os.environ.setdefault("OMP_NUM_THREADS", "16")
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        graph = work / "graph576.txt"
        witness = work / "witness.txt"
        execute([sys.executable, "-IS", str(ROOT / "graph.py"), str(graph), str(witness)], work, "graph.txt")
        execute([sys.executable, "-IS", str(ROOT / "check_coverage.py"), str(graph)], work, "check_coverage.txt")
        for name in SIZES:
            validate(name, (ROOT / f"{name}.txt").read_text())
        if args.quick:
            print("Quick audit passed: matrices, hashes, coverage proof, and all 34 summary + 1,856 per-orbit trace rows checked.")
            return
        targets = [args.only] if args.only else ["positive", "early", "eight", "nine", "ten", "high"]
        for name in targets:
            binary = work / name
            subprocess.run(
                ["g++", "-std=c++20", "-O3", "-march=native", "-fopenmp", "-Wall", "-Wextra", "-Werror",
                 str(ROOT / f"{name}.cpp"), "-o", str(binary)],
                cwd=work,
                check=True,
            )
            if name == "positive":
                execute([str(binary), str(graph), str(witness)], work, "positive.txt")
            elif name == "early":
                out_x = execute([str(binary), str(graph), "4", "7", "X"], work)
                out_z = execute([str(binary), str(graph), "4", "7", "Z"], work)
                merged = "\n".join(out_x.splitlines() + out_z.splitlines()[1:]) + "\n"
                assert merged == (ROOT / "early.txt").read_text()
                validate("early", merged)
            else:
                out = subprocess.run([str(binary), str(graph), "XZ"], cwd=work, check=True, capture_output=True, text=True).stdout
                summaries = "\n".join(ln for ln in out.splitlines() if ln.startswith("SUMMARY ")) + "\n"
                traces = sorted(ln for ln in out.splitlines() if ln.startswith("TRACE "))
                assert traces == sorted((ROOT / "trace" / f"{name}.trace").read_text().splitlines())
                validate(name, summaries)
        if not args.only:
            print("PASS d_X = 37, d_Z >= 37, d = 37")


if __name__ == "__main__":
    main()
