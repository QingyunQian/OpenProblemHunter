"""Certified lower bounds on rejection by the two-fault decoder."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
import os
from pathlib import Path
from random import Random
from subprocess import run, check_output
from tempfile import TemporaryDirectory
import memory
import pairs

# Only the XOR linearity matters. No probabilistic inference is made.
def project(s, cols):
    v = 0
    while s:
        bit = s & -s
        v ^= cols[bit.bit_length()-1]
        s ^= bit
    return v


def count(c, rounds, error, exe):
    n = c["n"]
    locs, bad = pairs.count(c, rounds, error)
    rows = memory.records(c, rounds, error)
    hist = Counter()
    for row in rows:
        options = {sig >> n for sig, w in row} | {0}
        for s,t in combinations(options,2):
            memory.require(s ^ t in options, "same location")
        for sig,w in row:
            hist[sig >> n] += w
    memory.require(sum(hist.values()) == 15*locs, "total")
    hist.pop(0)
    seq = sorted(hist)
    for seed in (73, 1733):
        rng = Random(seed)
        cols = [rng.getrandbits(24) for _ in range(max(seq).bit_length())]
        projected = [project(s, cols) for s in seq]
        table = [str(len(seq))]+[f"{x} {hist[s]}" for s,x in zip(seq, projected)]
        miss = int(check_output([str(exe)],input="\n".join(table).encode()))
        memory.require(0 <= miss <= min(comb(locs,3)*15**3, sum(hist.values())**3//6), "triple mass")
        print("seed",seed,"forced triple loss",miss,flush=True)
        for k in (10,30,100):
            p = Fraction(k,10**6)
            # Disjoint events with exactly 2 or exactly 3 faulty locations.
            prob = (bad * 15 * (1-p) + miss * p)*p*p*(1-p)**(locs-3)/(15**3)
            print(k,"ppm lower",memory.show(prob),flush=True)


def main():
    path = Path(__file__).resolve().parent
    with TemporaryDirectory() as d:
        exe = Path(d).resolve()/"misses"
        run([os.environ.get("CXX","c++"),"-std=c++17","-O3",str(path/"misses.cc"),"-o",str(exe)],check=True)
        c = memory.json.loads((path/"tanner128.json").read_text())
        for e in "XZ":
            count(c,3,e,exe)


if __name__ == "__main__":
    main()
