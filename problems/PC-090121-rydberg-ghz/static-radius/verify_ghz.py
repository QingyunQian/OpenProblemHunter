"""Independent full-space propagation for the three PC-90121 schedules."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

CASES = (
    ("tier1_ghz4_ideal", 4, 20, 5, 24, 10.8, .9999, .9999, 7.96127155),
    ("tier2_ghz6_blockade", 6, 15, 5, 36, 19.2, .9995, .9995, 19.19399384),
    ("tier3_ghz8_robust", 8, 12, 6, 64, 41.6, .999, .995, 40.30788515),
)


def propagate(n, v1, rows, scale):
    size = 1 << n
    bits = np.arange(size)
    occ = (bits[:, None] >> np.arange(n)) & 1
    number = occ.sum(axis=1)
    energy = sum(v1/(j-i)**6 * occ[:, i] * occ[:, j]
                 for j in range(n) for i in range(j))
    source, site = np.nonzero(occ)
    dest = source - (1 << site)
    lower = csr_matrix((np.ones(len(dest)), (dest, source)), shape=(size, size))
    state = np.zeros(size, complex)
    state[0] = 1
    for dt, om, phi, delta in rows:
        a = scale * om * np.exp(1j*phi) / 2
        h = a*lower + a.conjugate()*lower.T + diags(energy-delta*number)
        state = expm_multiply((-1j*dt)*h, state)
        if abs(np.linalg.norm(state)-1) > 1e-10:
            raise ArithmeticError("state norm drift")
    x = int("01"*(n//2), 2)
    y = (size-1) ^ x
    return float(abs(state[x]+state[y])**2/2)


def verify(path):
    tiers = json.loads(path.read_text())["tiers"]
    if set(tiers) != {row[0] for row in CASES}:
        raise ValueError("unexpected tier set")
    total = 0.
    for name,n,v1,dmax,kmax,tmax,fmin,rmin,prior in CASES:
        item = tiers[name]
        rows = np.array([item[key] for key in ("dt","omega","phi","delta")], float).T
        if rows.ndim != 2 or not 1 <= len(rows) <= kmax or not np.isfinite(rows).all():
            raise ValueError("size or nonfinite")
        t,o,p,d = rows.T
        if (min(t) < .02 or min(o) < 0 or max(o) > 1 or max(abs(p)) > np.pi
                or max(abs(d)) > dmax):
            raise ValueError("bounds")
        duration = float(sum(t))
        nom = propagate(n,v1,rows,1.)
        fm, fp = ((propagate(n,v1,rows,.98),propagate(n,v1,rows,1.02))
                  if n == 8 else (nom,nom))
        robust = (fm+fp)/2
        print(f"{name} K={len(t)} T={duration:.12f} nominal={nom:.12f} "
              f"minus={fm:.12f} plus={fp:.12f} robust={robust:.12f}")
        if not (nom >= fmin and robust >= rmin and duration <= tmax and duration < prior):
            raise ValueError("missing a target or no strict time improvement")
        total += duration
    print(f"Independent PASS, T_sum={total:.12f}")


if __name__ == "__main__":
    default = Path(__file__).parent/"submission"/"submission.json"
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else default)
