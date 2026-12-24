"""Exact energy of a Slater determinant with integer orbitals: python check_upper.py FILE.npz

FILE holds "case" (as in check.py, without tier) and integer matrices "up", "dn" of shape sites x electrons.
The state is the product of the two determinants; site x,y has index x*ly+y.
"""
import json
import sys
from fractions import Fraction

import numpy as np

from check import Reject, decimal, read_case, require


def projector(orbitals):
    """C (C^T C)^-1 C^T in exact fractions"""
    c = [[int(v) for v in row] for row in orbitals]
    n = len(c[0])
    rows = [[Fraction(sum(r[i] * r[j] for r in c)) for j in range(n)] + [Fraction(r[i]) for r in c] for i in range(n)]
    for i in range(n):
        pivot = rows[i][i]
        require(pivot != 0, "orbitals are linearly dependent")
        rows[i] = [v / pivot for v in rows[i]]
        for j in range(n):
            if j != i and rows[j][i]:
                f = rows[j][i]
                rows[j] = [a - f * b for a, b in zip(rows[j], rows[i])]
    inner = [r[n:] for r in rows]
    return [[sum(a * inner[i][x] for i, a in enumerate(row)) for x in range(len(c))] for row in c]


def hopping(lx, ly, tp):
    h = [[Fraction(0)] * (lx * ly) for _ in range(lx * ly)]
    for x in range(lx):
        for y in range(ly):
            for dx, dy, amp in [(1, 0, 1), (-1, 0, 1), (0, 1, 1), (0, -1, 1),
                                (1, 1, tp), (1, -1, tp), (-1, 1, tp), (-1, -1, tp)]:
                h[(x + dx) % lx * ly + (y + dy) % ly][x * ly + y] -= amp
    return h


def determinant_energy(case, up, dn):
    lx, ly, n = case["lx"], case["ly"], case["n"]
    for a in (up, dn):
        require(a.dtype == np.int64 and a.ndim == 2 and a.shape[0] == lx * ly, "orbital matrix")
    require(up.shape[1] + dn.shape[1] == n, "wrong number of electrons")
    h = hopping(lx, ly, Fraction(case["tp"]))
    pu, pd = projector(up), projector(dn)
    sites = range(lx * ly)
    return (sum(h[i][j] * (pu[i][j] + pd[i][j]) for i in sites for j in sites if h[i][j])
            + Fraction(case["u"]) * sum(pu[i][i] * pd[i][i] for i in sites))


def check(path):
    with np.load(path, allow_pickle=False) as f:
        require(set(f.files) == {"case", "up", "dn"}, "file must hold case, up and dn")
        case, up, dn = read_case(f["case"]), f["up"], f["dn"]
    energy = determinant_energy(case, up, dn)
    return {"case": case, "energy_per_site_at_most": decimal(energy / (case["lx"] * case["ly"]), 9, True)}


if __name__ == "__main__":
    try:
        print(json.dumps(check(sys.argv[1]), indent=1))
    except Reject as err:
        print("REJECTED:", err)
        sys.exit(1)
