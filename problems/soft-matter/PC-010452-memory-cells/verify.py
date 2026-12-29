# SPDX-License-Identifier: Apache-2.0
"""PC-10452. Run with no argument to simulate, or point to saved stdout from cells.cpp."""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib
import sys
import subprocess
from statistics import mean, stdev
from math import sqrt
from collections import defaultdict

def run():
    if len(sys.argv) > 1:
        return Path(sys.argv[1]).read_bytes()
    with TemporaryDirectory() as root:
        exe = str(Path(root)/"cells")
        src = str(Path(__file__).resolve().with_name("cells.cpp"))
        subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off",
                        src, "-o", exe], check=True)
        return subprocess.check_output([exe])

def positions(x):
    assert len(x) == n and set(x) <= {"0", "1"}
    return {i for i,c in enumerate(x) if c == "1"}

def profile(c, d):
    union = c | d
    return (len(c & d),len(union),len(c)*len(d)/n)

def stats(c):
    # two axial and two diagonal neighbours, then four steps along axes
    def pairs(a,b):
        return sum((((i//L+a)%L)*L+(i%L+b)%L) in c for i in c)
    return (len(c)*(len(c)-1)/(n-1), (pairs(0,1)+pairs(1,0))/2,
            (pairs(1,1)+pairs(1,-1))/2,(pairs(0,4)+pairs(4,0))/2)

def fmt(values):
    return " ".join("%.4f"%x for x in values)

def support(mask, active, eps):
    shuf, gate, inner, center, outer = mask
    # Contrast survives when an individual cell differs from the centre readout.
    ab = outer-center
    return [len(inner)/n,len(center)/n,len(outer)/n, shuf/n,
            (shuf-len(center))/n,len(gate)/n,len(active)/n,len(ab),
            len(ab & gate),len(ab & active),*stats(ab),*stats(active),
            len(center-inner),len(inner-center),len((inner-center)&active)]

raw = run()
print("SHA256",hashlib.sha256(raw).hexdigest())
groups = defaultdict(list)
for line in raw.decode().splitlines():
    row = iter(line.split())
    L,m,i = [int(next(row)) for _ in range(3)]
    n = L*L
    def read():
        return (int(next(row)),*[positions(next(row)) for _ in range(4)])
    cyc = positions(next(row))
    regular, narrow = read(),read()
    walk1 = positions(next(row))
    random1 = read()
    walk2 = positions(next(row))
    random2 = read()
    assert next(row,None) is None
    groups[L,m].append((i, [support(regular,cyc,.002),support(narrow,cyc,.001),
                             support(random1,walk1,.002)],
                         profile(cyc,walk1),profile(walk1,walk2),
                         profile(regular[1],random1[1]),
                         profile(random1[1],random2[1])))
print("sizes, strain, replicate count")
print("readout: H-, H0, H+, shuffled, shuffled-H0, SE, gate fraction, persistent fraction,"
      " share_gate+, share_persistent+, share_persistent-")
print("pairs: axial, diagonal, axial4 for added cells, then persistent cells")
print("overlap: Jaccard, intersection enrichment for each comparison")
for (L,m),g in sorted(groups.items()):
    assert [v[0] for v in g]==list(range(len(g)))
    print(L, m*.004,len(g))
    for j,key in enumerate(("cyc","half","walk")):
        rows = [v[1][j] for v in g]
        a = list(map(mean,zip(*rows)))
        se = stdev(v[4] for v in rows)/sqrt(len(g))
        print(key,fmt([*a[:5],se,*a[5:7],a[8]/a[7],a[9]/a[7],a[20]/a[19]]))
        print(" pairs",fmt([a[b+t]/a[b] for b in (10,14) for t in (1,2,3)]))
    for j,key in enumerate(("persistent cyc/walk","persistent walk/walk",
                            "gate cyc/walk", "gate walk/walk")):
        same,both,expected = map(sum,zip(*(v[2+j] for v in g)))
        print(key,fmt([same/both, same/expected]))
