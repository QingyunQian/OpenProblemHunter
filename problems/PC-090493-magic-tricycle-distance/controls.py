"""Recover upper witnesses with the DFS itself. Only for the positive controls."""
from pathlib import Path
import subprocess
from generate import matrices, span, reduce_high

if not __debug__:
    raise SystemExit("Enable assertions")


def check(binary, problem, w, h, s):
    with open(problem) as stream:
        r = subprocess.run(["./"+binary, str(w), "0", "1"], stdin=stream,
                           stdout=subprocess.PIPE, text=True)
    assert r.returncode == 2 and r.stdout.startswith(f"FOUND {w} tag ")
    support = sorted(map(int, r.stdout.split(":")[1].split()))
    assert len(set(support)) == len(support) == w and 0 <= support[0] <= support[-1] < 480
    v = sum(1 << q for q in support)
    assert not any((a & v).bit_count() % 2 for a in h)
    assert reduce_high(v, span(s))
    print("positive control", problem, w, "verified", *support)


hx, hz = matrices()
check("search", "Z", 14, hx, hz)
# Allow the known single-block X witness to be reached quickly.
# Only the control is restricted. The negative search uses the original binary.
source = Path("search.cpp").read_text()
target = "for(int l=0;l<3;l++){"
assert source.count(target) == 1
Path("xpos.cpp").write_text(source.replace(target,
    "for(int q=0;q<320;q++)block(q,1); for(int l=2;l<3;l++){"))
subprocess.run(["g++", "-std=c++17", "-O3", "xpos.cpp", "-o", "xpos"], check=True)
check("xpos", "X", 40, hz, hx)
