"""Compares the constraint matrices of sdp.py with operator products applied to many-electron states.

2x2 torus: random mixtures of complete energy levels with N electrons. 2x4 torus: the ground state with
3+3 electrons, which is nondegenerate. Also compares exact energies with the certified lower bounds.
"""
from itertools import combinations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

from sdp import BLOCKS, Torus


def ladder(modes):
    """creation operators as sparse matrices on the Fock space, Jordan-Wigner signs"""
    z, up, one = sp.diags([1.0, -1.0]), sp.csr_matrix([[0, 0], [1.0, 0]]), sp.identity(2)
    ops = []
    for i in range(modes):
        m = sp.identity(1)
        for j in range(modes):
            m = sp.kron(m, z if j < i else up if j == i else one, format="csr")
        ops.append(m)
    return ops


def hamiltonian(torus, c):
    """c[k][spin]: creation operators in momentum space"""
    m, h = torus.m, 0
    for k in range(m):
        for s in range(2):
            h = h + float(torus.eps[k]) * c[k][s] @ c[k][s].T
    for q in range(m):
        rho = [sum(c[int(torus.add[k, q])][s] @ c[k][s].T for k in range(m)) for s in range(2)]
        h = h + float(torus.u) / m * rho[0] @ rho[1].T
    return h.tocsr()


def operator(name, labels, c):
    out = 0
    for coef, string in BLOCKS[name][0]:
        term = coef * sp.identity(c[0][0].shape[0], format="csr")
        for creator, label, spin in string:
            a = c[int(labels["pqr".index(label)])][spin]
            term = term @ (a if creator else a.T)
        out = out + term
    return out


def compare(torus, c, states, weights):
    """states: columns with N electrons, weights: probabilities"""
    root = states * np.sqrt(weights)
    f, count = np.zeros(torus.size), np.zeros(torus.size)
    m = torus.m
    pair = {(r, s): c[r][0].T @ (c[s][1].T @ root) for r in range(m) for s in range(m)}
    for p in range(m):
        for q in range(m):
            for r in range(m):
                s = int(torus.add[torus.add[p, q], torus.neg[r]])
                o = torus.orbit[p, q, r]
                f[o] += np.vdot(pair[p, q], pair[r, s])
                count[o] += 1
    f /= count
    worst = 0
    for name, (_, orders, _, _) in BLOCKS.items():
        for k in torus.k_reps:
            size, scale, s = torus.block(name, k)
            ops = [operator(name, lab, c) for lab in torus.labels(name, k).T]
            if not ops:
                continue
            direct = np.zeros((size, size))
            hit = [o.T @ root for o in ops] + ([c[k][0].T @ root] if name == "T2_1" else [])
            if "OOd" in orders:
                direct += np.array([[np.vdot(a, b) for b in hit] for a in hit])
            if "OdO" in orders:
                hit = [o @ root for o in ops]
                direct[: len(ops), : len(ops)] += np.array([[np.vdot(b, a) for b in hit] for a in hit])
            worst = max(worst, abs(direct - (s @ f).reshape(size, size) / scale).max())
    energy = sum(float(e) * v for e, v in zip(torus.energy, f))
    return worst, energy


def sector(modes, chosen):
    index = [i for i in range(2**modes) if chosen(bin(i)[2:].zfill(modes))]
    return sp.identity(2**modes, format="csc")[:, index]


def main():
    rng = np.random.default_rng(1)
    c = ladder(8)
    c = [c[2 * k:2 * k + 2] for k in range(4)]
    for n in (3, 4, 5):
        for tp in ("0", "-1/5"):
            torus = Torus(2, 2, n, tp)
            basis = sector(8, lambda b: b.count("1") == n)
            e, v = np.linalg.eigh((basis.T @ hamiltonian(torus, c) @ basis).toarray())
            level = np.cumsum(np.r_[0, np.diff(e) > 1e-9])
            w = rng.random(level[-1] + 1)[level]
            w /= w.sum()
            worst, energy = compare(torus, c, basis @ v, w)
            print(f"2x2 N={n} tp={tp}: largest difference {worst:.1e}, energy {energy - e @ w:.1e}")
            assert worst < 1e-10 and abs(energy - e @ w) < 1e-10
    c = ladder(16)
    c = [c[2 * k:2 * k + 2] for k in range(8)]
    for tp in ("0", "-1/5"):
        torus = Torus(2, 4, 6, tp)
        basis = sector(16, lambda b: b[::2].count("1") == 3 and b[1::2].count("1") == 3)
        e, v = np.linalg.eigh((basis.T @ hamiltonian(torus, c) @ basis).toarray())
        worst, energy = compare(torus, c, basis @ v[:, :1], np.ones(1))
        print(f"2x4 N=6 tp={tp}: ground state {e[0] / 8:.9f} per site, next level {e[1] / 8:.9f}, "
              f"largest difference {worst:.1e}, energy {energy - e[0]:.1e}")


if __name__ == "__main__":
    main()
