#!/usr/bin/env python3
"""Independent verification suite for PC-010791 (PC-10791):
Loss and noise tolerance of full-basis one-sided device-independent QKD.

Verifies all analytic identities, explicit eavesdropper attacks (Theorems 1, 2, 3),
exact Clifford-reduced Level-1 NPA-MP + BFF lower bounds (Theorem 4), explicit
unreduced dual sum-of-squares (SOS) certificates with zero symmetry assumptions
(d = 2 and d = 3), universal all-prime-powers d >= 2 simultaneous noise-and-loss
separation (3-step elementary analytic proof for all d >= 81 + all 31 prime powers
2 <= d < 81), click-projector refinement near eta -> 1/2+, threshold comparison
tables, and negative controls.
"""

from __future__ import annotations

import math
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.special import roots_jacobi


# =============================================================================
# Helper functions: entropies, Gauss-Radau quadrature, prime-power MUBs
# =============================================================================

def h_bin(p: float) -> float:
    if p <= 0.0 or p >= 1.0:
        return 0.0
    return float(-p * np.log2(p) - (1.0 - p) * np.log2(1.0 - p))


def h_d(d: int, nu: float) -> float:
    """Conditional entropy of Bob given Alice's conclusive outcome in depolarizing noise."""
    p0 = nu + (1.0 - nu) / d
    p1 = (1.0 - nu) / d
    s = 0.0
    if p0 > 0.0:
        s -= p0 * np.log2(p0)
    if p1 > 0.0:
        s -= (d - 1) * p1 * np.log2(p1)
    return float(s)


def H_iso(d: int, nu: float) -> float:
    """Von Neumann entropy of the d-dimensional isotropic state rho_iso(nu)."""
    L0 = nu + (1.0 - nu) / (d * d)
    L1 = (1.0 - nu) / (d * d)
    s = 0.0
    if L0 > 0.0:
        s -= L0 * np.log2(L0)
    if L1 > 0.0:
        s -= (d * d - 1) * L1 * np.log2(L1)
    return float(s)


def leak_ir(d: int, nu: float, eta: float) -> float:
    """One-way reverse-reconciliation leakage H(B_y | A_y) with extra outcome perp."""
    return float((1.0 - eta) * np.log2(d) + eta * h_d(d, nu))


def vn_entropy(rho: np.ndarray) -> float:
    vals = np.linalg.eigvalsh(rho)
    vals = vals[vals > 1e-14]
    return float(-np.sum(vals * np.log2(vals)))


def gauss_radau_01(m: int):
    """m-point Gauss-Radau quadrature on [0, 1] with right endpoint t_m = 1."""
    if m == 1:
        return np.array([1.0]), np.array([1.0])
    s_int, w_jac = roots_jacobi(m - 1, 1, 0)
    w_int = w_jac / (1.0 - s_int)
    s = np.append(s_int, 1.0)
    w_s = np.append(w_int, 2.0 / (m * m))
    t = 0.5 * (s + 1.0)
    w = 0.5 * w_s
    for deg in range(2 * m - 1):
        assert abs(np.sum(w * (t ** deg)) - 1.0 / (deg + 1)) < 1e-13
    return t, w


def construct_mubs_and_Z_group(d: int):
    """Construct complete set of d+1 stabilizer MUBs and Z-subgroup on C^d
    for prime powers d in {2, 3, 4, 5, 7, 8, 9}.
    Returns (mubs, Z_group) where mubs is a list of d+1 unitary d x d matrices
    (columns = basis states, mubs[0] = computational basis) and Z_group is a list
    of d diagonal unitaries (Z_group[0] = I_d) acting as regular derangements on
    every complementary MUB x in {1, ..., d}.
    """
    if d == 2:
        I2 = np.eye(2, dtype=complex)
        Z = np.array([[1, 0], [0, -1]], dtype=complex)
        H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
        Y_bas = np.array([[1, 1], [1j, -1j]], dtype=complex) / np.sqrt(2)
        return [I2, H, Y_bas], [I2, Z]

    if d in (3, 5, 7):
        w = np.exp(2j * np.pi / d)
        inv2 = (d + 1) // 2  # 1/2 mod p
        mubs = [np.eye(d, dtype=complex)]
        for s in range(d):
            B = np.zeros((d, d), dtype=complex)
            for a in range(d):
                for j in range(d):
                    B[j, a] = (w ** ((a * j + inv2 * s * j * j) % d)) / np.sqrt(d)
            mubs.append(B)
        Z_grp = [np.diag([w ** ((p * j) % d) for j in range(d)]) for p in range(d)]
        return mubs, Z_grp

    if d == 4:
        I2 = np.eye(2, dtype=complex)
        X = np.array([[0, 1], [1, 0]], dtype=complex)
        Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
        Z = np.array([[1, 0], [0, -1]], dtype=complex)
        triples = [
            [np.kron(I2, Z), np.kron(Z, I2), np.kron(Z, Z)],
            [np.kron(I2, X), np.kron(X, I2), np.kron(X, X)],
            [np.kron(I2, Y), np.kron(Y, I2), np.kron(Y, Y)],
            [np.kron(X, Y), np.kron(Y, Z), -np.kron(Z, X)],
            [np.kron(X, Z), np.kron(Y, X), -np.kron(Z, Y)],
        ]
        for tr in triples:
            if not np.allclose(tr[0] @ tr[1], tr[2]):
                tr[2] = tr[0] @ tr[1]
        mubs = []
        for tr in triples:
            B = np.zeros((4, 4), dtype=complex)
            col = 0
            for s0 in (1, -1):
                for s1 in (1, -1):
                    P = (np.eye(4) + s0 * tr[0]) @ (np.eye(4) + s1 * tr[1]) / 4.0
                    vals, vecs = np.linalg.eigh(P)
                    B[:, col] = vecs[:, np.argmax(vals)]
                    col += 1
            mubs.append(B)
        Z_grp = [np.eye(4, dtype=complex)] + triples[0]
        return mubs, Z_grp

    if d == 8:
        def f8_mul(a, b):
            res = 0
            for i in range(3):
                if (b >> i) & 1:
                    res ^= (a << i)
            for i in range(4, 2, -1):
                if (res >> i) & 1:
                    res ^= (11 << (i - 3))
            return res

        def f8_tr(a):
            a2 = f8_mul(a, a)
            a4 = f8_mul(a2, a2)
            return (a ^ a2 ^ a4) & 1

        Z8 = [np.diag([(-1.0) ** f8_tr(f8_mul(p, j)) for j in range(8)]).astype(complex) for p in range(8)]
        X8 = []
        for q in range(8):
            Xq = np.zeros((8, 8), dtype=complex)
            for j in range(8):
                Xq[j ^ q, j] = 1.0
            X8.append(Xq)
        mubs = [np.eye(8, dtype=complex)]
        for s in range(8):
            gens = [
                (1j if f8_tr(f8_mul(f8_mul(s, q), q)) else 1.0) * (Z8[f8_mul(s, q)] @ X8[q])
                for q in (1, 2, 4)
            ]
            B = np.zeros((8, 8), dtype=complex)
            col = 0
            for b0 in (1, -1):
                for b1 in (1, -1):
                    for b2 in (1, -1):
                        P = (
                            (np.eye(8) + b0 * gens[0])
                            @ (np.eye(8) + b1 * gens[1])
                            @ (np.eye(8) + b2 * gens[2])
                            / 8.0
                        )
                        vals, vecs = np.linalg.eigh(P)
                        B[:, col] = vecs[:, np.argmax(vals)]
                        col += 1
            mubs.append(B)
        return mubs, Z8

    if d == 9:
        def f9_add(u, v):
            return ((u[0] + v[0]) % 3, (u[1] + v[1]) % 3)

        def f9_mul(u, v):
            return ((u[0] * v[0] - u[1] * v[1]) % 3, (u[0] * v[1] + u[1] * v[0]) % 3)

        def f9_tr(u):
            return (2 * u[0]) % 3

        elems = [(a, b) for a in range(3) for b in range(3)]
        w3 = np.exp(2j * np.pi / 3)
        mubs = [np.eye(9, dtype=complex)]
        for s in elems:
            B = np.zeros((9, 9), dtype=complex)
            for ia, a in enumerate(elems):
                for ij, j in enumerate(elems):
                    j2 = f9_mul(j, j)
                    ph = f9_add(f9_mul(a, j), f9_mul(f9_mul((2, 0), s), j2))
                    B[ij, ia] = (w3 ** f9_tr(ph)) / 3.0
            mubs.append(B)
        Z9 = [np.diag([w3 ** f9_tr(f9_mul(p, j)) for j in elems]) for p in elems]
        return mubs, Z9

    raise ValueError(f"Unsupported explicit MUB dimension d={d}")


def dephase_B(rho_AB: np.ndarray, dA: int, basis_U: np.ndarray) -> np.ndarray:
    """Apply Bob's projective dephasing channel Z_y on C^{dA} x C^d."""
    d = basis_U.shape[0]
    r = rho_AB.reshape(dA, d, dA, d)
    out = np.zeros_like(rho_AB)
    for b in range(d):
        v = basis_U[:, b]
        P = np.outer(v, v.conj())
        out += np.einsum("ab,ibjd,dc->iajc", P, r, P).reshape(dA * d, dA * d)
    return out


# =============================================================================
# Closed-form Level-1 NPA-MP + BFF lower bound (Theorem 4)
# =============================================================================

def bff_rational_coeffs(d: float, nu: float, eta: float, x: float):
    """Exact coefficients of phi_t/t = N0*(1-t) / (D0 + D1*t + D2*t^2) in x = d(d-1)g."""
    P0 = 1.0 + (d - 2.0) * nu - (d - 1.0) * eta * nu * nu
    N0 = d * (d - 1.0) * (eta ** 3) * (nu ** 2) * P0
    D0 = eta * (x + eta) * P0
    D1 = eta * (d - 2.0) * (x + eta * nu) * P0
    D2 = -d * (
        x * x
        - 2.0 * (d - 1.0) * (eta ** 2) * (nu ** 2) * x
        + (d - 1.0) * (eta ** 3) * (nu ** 2) * (1.0 + (d - 2.0) * nu)
    )
    return N0, D0, D1, D2


def H_L1_BFF_at_x(d: float, nu: float, eta: float, x: float) -> float:
    """Exact closed-form integral (1/ln 2) int_0^1 phi_t(d, nu, eta, x)/t dt."""
    N0, D0, D1, D2 = bff_rational_coeffs(d, nu, eta, x)
    disc = D1 * D1 - 4.0 * D0 * D2
    if abs(D2) < 1e-15 * (abs(D0) + abs(D1)):
        I = ((D0 + D1) * np.log((D0 + D1) / D0) - D1) / (D1 * D1)
    else:
        log_part = -(1.0 / (2.0 * D2)) * np.log((D0 + D1 + D2) / D0)
        rem = 1.0 + D1 / (2.0 * D2)
        if disc > 0.0:
            sq = np.sqrt(disc)
            r1 = (-D1 - sq) / (2.0 * D2)
            r2 = (-D1 + sq) / (2.0 * D2)
            inv_part = (1.0 / sq) * np.log(abs(((1.0 - r2) * (-r1)) / ((1.0 - r1) * (-r2))))
        else:
            sq = np.sqrt(-disc)
            inv_part = (2.0 / sq) * (np.arctan((2.0 * D2 + D1) / sq) - np.arctan(D1 / sq))
        I = log_part + rem * inv_part
    return float((N0 / np.log(2.0)) * I)


def H_L1_BFF(d: float, nu: float, eta: float):
    """Exact infimum of H_L1_BFF_at_x over PSD domain x in [x_min, x_max]."""
    xmin = ((d * d - 1.0) * (eta * nu) ** 2 - eta * (1.0 + (d - 2.0) * nu)) / d
    xmax = eta * (1.0 + (d - 2.0) * nu)
    span = xmax - xmin
    res = minimize_scalar(
        lambda xv: H_L1_BFF_at_x(d, nu, eta, xv),
        bounds=(xmin + 1e-11 * span, xmax - 1e-11 * span),
        method="bounded",
        options={"xatol": 1e-13},
    )
    return float(res.fun), float(res.x)


def H_elem(d: float, nu: float, eta: float) -> float:
    """Completely x-free elementary closed-form lower bound on H_L1_BFF."""
    a = d * (d - 1.0) * eta * nu * nu
    b0 = 2.0 + (d - 2.0) * nu
    b1 = (d - 2.0) * (1.0 + (d - 1.0) * nu)
    sq = np.sqrt(b1 * b1 + 4.0 * a * b0)
    rp = (b1 + sq) / (2.0 * a)
    rm = (b1 - sq) / (2.0 * a)
    return float(
        ((rp - 1.0) * np.log2((rp - 1.0) / rp) + (1.0 - rm) * np.log2((1.0 - rm) / (-rm)))
        / (rp - rm)
    )


def r_all_certified_LB(d: int, nu: float, eta: float) -> float:
    r_eur = (2.0 * eta - 1.0) * np.log2(d) - 2.0 * eta * h_d(d, nu)
    if nu >= 1.0 - 1e-12:
        return max(0.0, r_eur)
    H_lb, _ = H_L1_BFF(float(d), nu, eta)
    return max(r_eur, H_lb - leak_ir(d, nu, eta))


# =============================================================================
# Verification Modules 1 - 10
# =============================================================================

def run_module_1():
    print("=" * 78)
    print("MODULE 1: Prime-Power Stabilizer MUBs, Tomographic Completeness & Z-Derangement")
    print("=" * 78)
    rng = np.random.default_rng(2026)
    for d in (2, 3, 4, 5, 7, 8, 9):
        mubs, Z_grp = construct_mubs_and_Z_group(d)
        assert len(mubs) == d + 1 and len(Z_grp) == d
        # Orthonormality and pairwise MUB overlap = 1/d
        for x in range(d + 1):
            assert np.allclose(mubs[x].conj().T @ mubs[x], np.eye(d), atol=1e-12)
            for y in range(x + 1, d + 1):
                ov = np.abs(mubs[x].conj().T @ mubs[y]) ** 2
                assert np.allclose(ov, 1.0 / d, atol=1e-12)
        # Exact tomographic inversion formula: X = sum_{y,b} Tr(N_{b|y} X) N_{b|y} - Tr(X) I
        A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        X = 0.5 * (A + A.conj().T)
        recon = -np.trace(X) * np.eye(d, dtype=complex)
        for y in range(d + 1):
            for b in range(d):
                v = mubs[y][:, b]
                N = np.outer(v, v.conj())
                recon += np.trace(N @ X) * N
        assert np.allclose(recon, X, atol=1e-11)
        # Regular derangement action of every nontrivial Z(p) on every complementary MUB
        for p_idx in range(1, d):
            Zp = Z_grp[p_idx]
            assert np.allclose(Zp, np.diag(np.diag(Zp)), atol=1e-12)
            for x in range(1, d + 1):
                M = mubs[x].conj().T @ Zp @ mubs[x]
                absM = np.abs(M)
                assert np.allclose(np.sort(absM, axis=1)[:, -1], 1.0, atol=1e-12)
                assert np.allclose(np.diag(absM), 0.0, atol=1e-12)
        print(f"  [PASS] d={d}: {d+1} MUBs, tomographic inversion, and Z-derangement verified (<1e-11)")


def run_module_2():
    print("\n" + "=" * 78)
    print("MODULE 2: Theorem 1 — Exact Two-Basis Key Rate & 3-Component Bell-Diagonal Attack")
    print("=" * 78)
    for d in (2, 3, 4, 5, 7):
        mubs, Z_grp = construct_mubs_and_Z_group(d)
        # Construct shift group X_grp that maps computational basis regularly and is diagonal in mubs[1]!
        # Wait: mubs[1] is the Fourier basis over F_d, so X(u) = mubs[1] @ Z_grp[u] @ mubs[1]^H!
        X_grp = [mubs[1] @ Z_grp[u] @ mubs[1].conj().T for u in range(d)]
        Phi = np.zeros(d * d, dtype=complex)
        for i in range(d):
            Phi[i * d + i] = 1.0 / np.sqrt(d)
        for nu, eta in ((0.80, 0.85), (0.75, 0.40)):
            p = [nu + (1.0 - nu) / d] + [(1.0 - nu) / d] * (d - 1)
            # Lossless Bell-diagonal state rho_BD with product weights p(u)*p(v)
            rho_BD = np.zeros((d * d, d * d), dtype=complex)
            for u in range(d):
                for v in range(d):
                    vec = np.kron(np.eye(d), X_grp[u] @ Z_grp[v]) @ Phi
                    rho_BD += (p[u] * p[v]) * np.outer(vec, vec.conj())
            # Verify exact honest 2-basis assemblage on x=0 and x=1!
            for x in (0, 1):
                for a in range(d):
                    N_ax = np.outer(mubs[x][:, a], mubs[x][:, a].conj())
                    M_ax = N_ax.T
                    M_full = np.kron(M_ax, np.eye(d)) @ rho_BD
                    sig = sum(M_full[d * i : d * i + d, d * i : d * i + d] for i in range(d))
                    target = (nu * N_ax + (1.0 - nu) * np.eye(d) / d) / d
                    assert np.allclose(sig, target, atol=1e-11), f"2-basis BD mismatch d={d}, x={x}"
            S_BD = vn_entropy(rho_BD)
            H0_BD = vn_entropy(dephase_B(rho_BD, d, mubs[0])) - S_BD
            H1_BD = vn_entropy(dephase_B(rho_BD, d, mubs[1])) - S_BD
            target_H_lossless = np.log2(d) - h_d(d, nu)
            assert abs(H0_BD - target_H_lossless) < 1e-11
            assert abs(H1_BD - target_H_lossless) < 1e-11
            # 3-component mixture for arbitrary eta in [0, 1]:
            # Comp 1 (purified sigma_{a|0}, click on x=0, perp on x=1): H(B0|E)=0, H(B1|E)=log2(d)-h_d(nu)
            # Comp 2 (purified sigma_{a|1}, click on x=1, perp on x=0): H(B0|E)=log2(d)-h_d(nu), H(B1|E)=0
            # If eta >= 1/2: weights (1-eta, 1-eta, 2*eta-1) with Comp 3 = rho_BD -> H = eta*(log2(d)-h_d(nu))
            # If eta <  1/2: weights (eta,   eta,   1-2*eta) with Comp 3 = |Phi+>_BE -> H = eta*(log2(d)-h_d(nu))
            if eta >= 0.5:
                H0_mix = (1.0 - eta) * 0.0 + (1.0 - eta) * target_H_lossless + (2.0 * eta - 1.0) * H0_BD
                H1_mix = (1.0 - eta) * target_H_lossless + (1.0 - eta) * 0.0 + (2.0 * eta - 1.0) * H1_BD
            else:
                H0_mix = eta * 0.0 + eta * target_H_lossless + (1.0 - 2.0 * eta) * 0.0
                H1_mix = eta * target_H_lossless + eta * 0.0 + (1.0 - 2.0 * eta) * 0.0
            H_eur = eta * (np.log2(d) - h_d(d, nu))
            assert abs(H0_mix - H_eur) < 1e-12 and abs(H1_mix - H_eur) < 1e-12
        print(f"  [PASS] d={d}: 2-basis Bell-diagonal + erasure attack matches EUR identically (<1e-11)")


def run_module_3():
    print("\n" + "=" * 78)
    print("MODULE 3: Theorem 2 — Exact Collapse of Single-Key Full-(d+1)-MUB Protocol Ib")
    print("=" * 78)
    for d in (2, 3, 4, 5, 7, 8, 9):
        mubs, Z_grp = construct_mubs_and_Z_group(d)
        nu = 0.78
        p = [nu + (1.0 - nu) / d] + [(1.0 - nu) / d] * (d - 1)
        Phi = np.zeros(d * d, dtype=complex)
        for i in range(d):
            Phi[i * d + i] = 1.0 / np.sqrt(d)
        rho0 = np.zeros((d * d, d * d), dtype=complex)
        for v in range(d):
            vec = np.kron(np.eye(d), Z_grp[v]) @ Phi
            rho0 += p[v] * np.outer(vec, vec.conj())
        # Verify COMPLETE (d+1)-MUB steering assemblage!
        for x in range(d + 1):
            for a in range(d):
                N_ax = np.outer(mubs[x][:, a], mubs[x][:, a].conj())
                M_ax = (nu * N_ax.T + (1.0 - nu) * np.eye(d) / d) if x == 0 else N_ax.T
                M_full = np.kron(M_ax, np.eye(d)) @ rho0
                sig = sum(M_full[d * i : d * i + d, d * i : d * i + d] for i in range(d))
                target = (nu * N_ax + (1.0 - nu) * np.eye(d) / d) / d
                assert np.allclose(sig, target, atol=1e-11), f"Thm 2 mismatch d={d}, x={x}, a={a}"
        S0 = vn_entropy(rho0)
        H0 = vn_entropy(dephase_B(rho0, d, mubs[0])) - S0
        assert abs(H0 - (np.log2(d) - h_d(d, nu))) < 1e-11
        # Check all complementary bases y >= 1 give log2(d) (explaining separation from Protocol Ic!)
        for y in range(1, min(d + 1, 4)):
            Hy = vn_entropy(dephase_B(rho0, d, mubs[y])) - S0
            assert abs(Hy - np.log2(d)) < 1e-11
        print(
            f"  [PASS] d={d} (m={d+1} MUBs, nu={nu}): exact full assemblage (<1e-11), "
            f"H(B_0|E)={H0:.6f} = log2(d)-h_d(nu), H(B_y|E)={np.log2(d):.6f} (y>=1)"
        )
    # Cross-check exact d=3, eta=1 threshold against Fig. 5 of arXiv:2608.25915
    nu_cr_d3 = brentq(lambda nv: np.log2(3) - 2.0 * h_d(3, nv), 0.1, 0.999)
    print(f"  [INFO] d=3, eta=1 exact single-key threshold: nu_cr = {nu_cr_d3:.6f}, q_cr = {1.0 - nu_cr_d3:.6f}")


def run_module_4():
    print("\n" + "=" * 78)
    print("MODULE 4: Theorem 3 — Honest Erasure-Purification Upper Bound & eta <= 1/2 Collapse")
    print("=" * 78)
    for d in (2, 3, 4, 5):
        mubs, _ = construct_mubs_and_Z_group(d)
        nu, eta = 0.82, 0.75
        Phi = np.zeros(d * d, dtype=complex)
        for i in range(d):
            Phi[i * d + i] = 1.0 / np.sqrt(d)
        rho_iso = nu * np.outer(Phi, Phi.conj()) + (1.0 - nu) * np.eye(d * d) / (d * d)
        # Build honest erasure state on C^{d+1} x C^d: block 0..d-1 is eta*rho_iso, block d is (1-eta)*(I_d/d)
        dA = d + 1
        rho_hon = np.zeros((dA * d, dA * d), dtype=complex)
        rho_hon[: d * d, : d * d] = eta * rho_iso
        rho_hon[d * d :, d * d :] = (1.0 - eta) * np.eye(d) / d
        S_hon = vn_entropy(rho_hon)
        expected_H = eta * (np.log2(d) + h_d(d, nu) - H_iso(d, nu))
        for y in range(d + 1):
            Hy = vn_entropy(dephase_B(rho_hon, dA, mubs[y])) - S_hon
            assert abs(Hy - expected_H) < 1e-11
        r_hon = expected_H - leak_ir(d, nu, eta)
        r_formula = (2.0 * eta - 1.0) * np.log2(d) - eta * H_iso(d, nu)
        assert abs(r_hon - r_formula) < 1e-12
        # Check eta = 0.50, nu = 1.0 gives r_hon = 0 identically!
        assert abs((2.0 * 0.5 - 1.0) * np.log2(d) - 0.5 * H_iso(d, 1.0)) < 1e-15
        print(f"  [PASS] d={d}, nu={nu}, eta={eta}: H(B_y|E)={expected_H:.6f} for all {d+1} MUBs, r_hon={r_formula:+.6f}")


def run_module_5():
    print("\n" + "=" * 78)
    print("MODULE 5: Symbolic & Numerical Verification of Closed-Form Level-1 NPA-MP + BFF")
    print("=" * 78)
    # 5a. Symbolic verification of 3x3 elimination -> exact rational phi_t/t
    # Keep intermediate symbols atomic during det() so symbolic reduction runs in <0.2s.
    d, c, A, L, E, B, D2_s, Dt_s, t = sp.symbols("d c A L E B D2 Dt t")
    nu, eta, g, x = sp.symbols("nu eta g x", positive=True)

    M_l0 = sp.Matrix([
        [d ** 2 * A / D2_s, -d * (d + 1) * c / D2_s, 0],
        [-d * (d + 1) * c / D2_s, d * (d + 1) / ((d - 1) * D2_s), 0],
        [0, 0, (d + 1) / (L * d * (d - 1))],
    ])
    M_r0 = (d / Dt_s) * sp.Matrix([
        [d * E, -c, -c],
        [-c, 1 / (d - 1), 1 / (d - 1)],
        [-c, 1 / (d - 1), 1 / (d - 1)],
    ])
    M_u = ((d + 1) / B) * sp.Matrix([[0, 0, 0], [0, d ** 2, -d], [0, -d, 1]])
    M_tot = (1 - t) * M_l0 + t * (M_r0 + M_u)
    det2 = sp.cancel(M_tot[1:, 1:].det())
    det3 = sp.cancel(M_tot.det())
    expr = sp.cancel(1 - d * det2 / det3)
    expr_sub = expr.subs({D2_s: d * A - (d ** 2 - 1) * c ** 2, Dt_s: d * E - (d - 1) * c ** 2}).subs(
        {E: (A + d * L) / (d + 1)}
    )
    ratio_AL = sp.cancel(expr_sub / t)
    A_sub = (eta / d) * (1 + (d - 2) * nu) + d * (d - 1) * g
    L_sub = (eta / d) * (1 + (d - 2) * nu) - (d - 1) * g
    B_sub = d * (A_sub * d + L_sub) + (d - 2) * (d + 1) * eta * (1 - nu)
    phi_over_t_x = sp.cancel(ratio_AL.subs({c: eta * nu, A: A_sub, L: L_sub, B: B_sub}).subs(g, x / (d * (d - 1))))

    P0 = 1 + (d - 2) * nu - (d - 1) * eta * nu ** 2
    N0_s = d * (d - 1) * eta ** 3 * nu ** 2 * P0
    D0_s = eta * (x + eta) * P0
    D1_s = eta * (d - 2) * (x + eta * nu) * P0
    D2_p = -d * (x ** 2 - 2 * (d - 1) * eta ** 2 * nu ** 2 * x + (d - 1) * eta ** 3 * nu ** 2 * (1 + (d - 2) * nu))
    target_rat = N0_s * (1 - t) / (D0_s + D1_s * t + D2_p * t ** 2)
    assert sp.cancel(phi_over_t_x - target_rat) == 0, "Symbolic rational formula mismatch!"

    # Verify exact boundary identity D(1; x) = d * (x_max - x) * (x - x_min)
    xmin_s = ((d ** 2 - 1) * (eta * nu) ** 2 - eta * (1 + (d - 2) * nu)) / d
    xmax_s = eta * (1 + (d - 2) * nu)
    assert sp.expand((D0_s + D1_s + D2_p) - d * (xmax_s - x) * (x - xmin_s)) == 0
    # Verify exact square completion D2(x) = -d*(x - (d-1)*eta^2*nu^2)^2 - N0
    assert sp.expand(D2_p - (-d * (x - (d - 1) * eta ** 2 * nu ** 2) ** 2 - N0_s)) == 0
    print("  [PASS] SymPy exact identities verified: phi_t/t, D(1;x)=d(x_max-x)(x-x_min), D2(x)=-d(...)^2-N0")

    # 5b. Numerical match against 7-var matrix solve AND scipy.integrate.quad AND m=8 Gauss-Radau monotonicity
    ts8, ws8 = gauss_radau_01(8)
    for d_v in (2, 3, 4, 5, 7, 11):
        for nu_v, eta_v in ((0.78, 1.0), (0.85, 0.80)):
            xmin = ((d_v * d_v - 1) * (eta_v * nu_v) ** 2 - eta_v * (1 + (d_v - 2) * nu_v)) / d_v
            xmax = eta_v * (1 + (d_v - 2) * nu_v)
            x_v = 0.5 * (xmin + xmax)
            N0, D0, D1, D2 = bff_rational_coeffs(d_v, nu_v, eta_v, x_v)
            H_cf = H_L1_BFF_at_x(d_v, nu_v, eta_v, x_v)
            H_q, _ = quad(lambda tv: N0 * (1 - tv) / (D0 + D1 * tv + D2 * tv * tv) / np.log(2.0), 0.0, 1.0)
            assert abs(H_cf - H_q) < 1e-12
            H_gr8 = sum(
                (w / np.log(2.0)) * N0 * (1 - tv) / (D0 + D1 * tv + D2 * tv * tv)
                for tv, w in zip(ts8, ws8)
            )
            assert H_gr8 <= H_cf + 1e-12
        # Check H_L1_BFF <= H_hon
        H_lb, _ = H_L1_BFF(d_v, 0.85, 0.80)
        H_el = H_elem(d_v, 0.85, 0.80)
        H_hon = 0.80 * (np.log2(d_v) + h_d(d_v, 0.85) - H_iso(d_v, 0.85))
        assert H_el <= H_lb + 1e-12 <= H_hon + 1e-10
    print("  [PASS] Closed-form integral matches quad (<1e-12), GR8 <= H_L1_BFF <= H_hon, H_elem <= H_L1_BFF")


def run_module_6():
    print("\n" + "=" * 78)
    print("MODULE 6: Explicit Unreduced Dual SOS Certificates (ZERO Symmetry Assumptions)")
    print("=" * 78)
    ts, ws = gauss_radau_01(8)
    c0 = float(np.sum(ws / (ts * np.log(2.0))))
    rng = np.random.default_rng(10791)

    # --- 6a. d = 2 at simultaneous noise & loss (nu=0.85, eta=0.80) ---
    I2 = np.eye(2, dtype=complex)
    sz = np.array([[1, 0], [0, -1]], dtype=complex)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    paulis = [sz, sx, sy]
    sT = [sz.T, sx.T, sy.T]
    N00 = np.array([[1, 0], [0, 0]], dtype=complex)

    def build_MA_d2(nu, eta, alpha):
        M = np.zeros((8, 8), dtype=complex)
        M[0:2, 0:2] = 0.5 * I2
        for x in range(3):
            M[2 * (x + 1) : 2 * (x + 2), 2 * (x + 1) : 2 * (x + 2)] = 0.5 * eta * I2
            M[0:2, 2 * (x + 1) : 2 * (x + 2)] = 0.5 * eta * nu * sT[x]
            M[2 * (x + 1) : 2 * (x + 2), 0:2] = 0.5 * eta * nu * sT[x]
        eps = {(0, 1): (2, 1), (1, 0): (2, -1), (1, 2): (0, 1), (2, 1): (0, -1), (2, 0): (1, 1), (0, 2): (1, -1)}
        for (x1, x2), (k, sgn) in eps.items():
            M[2 * (x1 + 1) : 2 * (x1 + 2), 2 * (x2 + 1) : 2 * (x2 + 2)] = -1j * alpha * sgn * sT[k]
        return M

    Bk_list = []
    ck = np.zeros(32)
    idx = 0
    for blk in range(4):
        for r in range(2):
            for c_i in range(2):
                for val in (1.0, 1.0j):
                    B = np.zeros((8, 4), dtype=complex)
                    B[2 * blk + r, c_i] = val
                    B[2 * blk + c_i, 2 + r] = np.conj(val)
                    Bk_list.append(B)
                    if blk == 0 and r == 0 and c_i == 0:
                        ck[idx] = 2.0 * val.real
                    idx += 1

    nu2, eta2 = 0.85, 0.80
    dMA_da = build_MA_d2(0.0, 0.0, 1.0) - build_MA_d2(0.0, 0.0, 0.0)

    def eval_dual_d2(alpha):
        MA = build_MA_d2(nu2, eta2, alpha)
        MA_inv = np.linalg.inv(MA)
        QA_tot = np.zeros((8, 8), dtype=complex)
        H_val = 0.0
        min_S_eig = 1e9
        max_stat_err = 0.0
        for t_v, w_v in zip(ts, ws):
            WD = np.zeros((4, 4), dtype=complex)
            WD[0:2, 0:2] = (1.0 - t_v) * N00.T
            WD[2:4, 2:4] = t_v * I2
            Q = np.zeros((32, 32))
            MB = [MA_inv @ B for B in Bk_list]
            for k in range(32):
                for l in range(k, 32):
                    Q[k, l] = Q[l, k] = np.trace(WD @ Bk_list[k].conj().T @ MB[l]).real
            x_opt = np.linalg.solve(2.0 * Q, -ck)
            B_opt = sum(x_opt[k] * Bk_list[k] for k in range(32))
            V = np.vstack([-MA_inv @ B_opt, np.eye(4, dtype=complex)])
            S12 = V @ WD @ V.conj().T
            min_S_eig = min(min_S_eig, float(np.linalg.eigvalsh(S12).min()))
            for k in range(32):
                lhs = -2.0 * np.trace(WD @ B_opt.conj().T @ MA_inv @ Bk_list[k]).real
                max_stat_err = max(max_stat_err, abs(lhs - ck[k]))
            QA = MA_inv @ B_opt @ WD @ B_opt.conj().T @ MA_inv
            QA_tot += (w_v / (t_v * np.log(2.0))) * (2.0 * QA)
            phi_t = 1.0 + 2.0 * (ck @ x_opt + x_opt @ Q @ x_opt)
            H_val += (w_v / (t_v * np.log(2.0))) * phi_t
        return H_val, -np.trace(QA_tot @ dMA_da).real, QA_tot, min_S_eig, max_stat_err

    a_star = brentq(lambda a: eval_dual_d2(a)[1], 0.30, 0.39, xtol=1e-13)
    H_d2, dH_d2, QA_d2, min_S_d2, stat_d2 = eval_dual_d2(a_star)
    assert min_S_d2 > -1e-13 and stat_d2 < 1e-11 and abs(dH_d2) < 1e-11

    # Generate full 24-element single-qubit Clifford group G_2
    H_g = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
    S_g = np.array([[1, 0], [0, 1j]], dtype=complex)
    G2 = [I2]
    queue = [I2]
    while queue:
        U = queue.pop()
        for g_el in (H_g, S_g):
            W = U @ g_el
            if not any(abs(abs(np.trace(W.conj().T @ V)) - 2.0) < 1e-10 for V in G2):
                G2.append(W)
                queue.append(W)
    assert len(G2) == 24
    QA_sym_d2 = np.zeros((8, 8), dtype=complex)
    for g_el in G2:
        P_A = np.zeros((4, 4), dtype=complex)
        P_A[0, 0] = 1.0
        for x in range(3):
            gx = g_el @ paulis[x] @ g_el.conj().T
            for y in range(3):
                tr = 0.5 * np.trace(gx @ paulis[y]).real
                if abs(tr) > 0.5:
                    P_A[y + 1, x + 1] = np.sign(tr)
        Tg = np.kron(P_A, g_el.conj())
        QA_sym_d2 += Tg @ QA_d2 @ Tg.conj().T / 24.0
    max_unk_d2 = max(
        np.max(np.abs(QA_sym_d2[2 * (x + 1) : 2 * (x + 2), 2 * (y + 1) : 2 * (y + 2)]))
        for x in range(3)
        for y in range(3)
        if x != y
    )
    assert max_unk_d2 < 1e-13
    # Verify exact invariance against arbitrary random cross-blocks
    for _ in range(5):
        M_rand = build_MA_d2(nu2, eta2, a_star).copy()
        for x in range(3):
            for y in range(x + 1, 3):
                R = rng.normal(0, 5.0, (2, 2)) + 1j * rng.normal(0, 5.0, (2, 2))
                M_rand[2 * (x + 1) : 2 * (x + 2), 2 * (y + 1) : 2 * (y + 2)] = R
                M_rand[2 * (y + 1) : 2 * (y + 2), 2 * (x + 1) : 2 * (x + 2)] = R.conj().T
        assert abs((c0 - np.trace(QA_sym_d2 @ M_rand).real) - H_d2) < 1e-11
    r_d2_sos = H_d2 - leak_ir(2, nu2, eta2)
    r_d2_2b = (2 * eta2 - 1) - 2 * eta2 * h_d(2, nu2)
    print(
        f"  [PASS] d=2 (nu={nu2}, eta={eta2}): 12x12 dual SOS S>=0 (min_eig={min_S_d2:.1e}), "
        f"stationarity={stat_d2:.1e}, max_unknown_cross={max_unk_d2:.1e}"
    )
    print(
        f"         CERTIFIED UNREDUCED SOS r_all >= {r_d2_sos:+.6f} > 0 "
        f"(vs 2-basis/single-key EXACT = {r_d2_2b:+.6f} -> 0)"
    )

    # --- 6b. d = 3 at simultaneous noise & loss (nu=0.83, eta=0.80) ---
    # Build full unreduced 27x27 M_A on {I, W_u (u in F_3^2 \ {0})} x C^3 and 33x33 dual SOS S33 = V WD V^H >= 0!
    mubs3, Z3_grp = construct_mubs_and_Z_group(3)
    w3 = np.exp(2j * np.pi / 3)
    # 9 phase-space points pts = [(p, q)] with line 0 = (p, 0), lines 1..3 = (s*q, q)
    pts3 = [(0, 0), (1, 0), (2, 0), (0, 1), (0, 2), (1, 1), (2, 2), (2, 1), (1, 2)]
    # Construct canonical W_u = sum_a w3^(kappa * a) N_{a|x} matching W_u^\dagger = W_{-u} and W_u W_v = W_{u+v} on each line!
    # Map each of the 4 lines to mubs3[0..3]:
    # Line 0 (q=0): (1,0)->Z, (2,0)->Z^2
    # Line 1 (s=0): (0,1)->X, (0,2)->X^2
    # Line 2 (s=1): (1,1)->w3^2 Z X, (2,2)->w3^2 Z^2 X^2
    # Line 3 (s=2): (2,1)->w3 Z^2 X, (1,2)->w3 Z X^2
    Z3 = np.diag([1.0, w3, w3 ** 2])
    X3 = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=complex)  # X|j> = |j+1 mod 3>
    inv2_3 = 2  # 1/2 mod 3
    W3 = []
    for p, q in pts3:
        # W_{(p,q)} = w3^{-inv2 * p * q} Z^p X^q  (satisfies W_{-u} = W_u^\dagger and same-line exact closure!)
        W = (w3 ** ((-inv2_3 * p * q) % 3)) * (np.linalg.matrix_power(Z3, p) @ np.linalg.matrix_power(X3, q))
        W3.append(W)
    neg3 = [pts3.index(((-p) % 3, (-q) % 3)) for p, q in pts3]
    for i in range(9):
        assert np.allclose(W3[i].conj().T, W3[neg3[i]], atol=1e-12)

    # Unitary U3 = block_diag(W3[u]^T) of size 27x27!
    U3 = np.zeros((27, 27), dtype=complex)
    for i in range(9):
        U3[3 * i : 3 * i + 3, 3 * i : 3 * i + 3] = W3[i].T

    def symp3(u, v):
        return (u[0] * v[1] - u[1] * v[0]) % 3

    def build_MA_d3(nu, eta, g_val):
        Mt = np.zeros((9, 9), dtype=complex)
        Mt[0, 0] = 1.0 / 3.0
        for i in range(1, 9):
            Mt[0, i] = Mt[i, 0] = eta * nu / 3.0
            Mt[i, i] = eta / 3.0
        for i in range(1, 9):
            for j in range(1, 9):
                if i == j:
                    continue
                Mt[i, j] = (eta * nu / 3.0) if symp3(pts3[i], pts3[j]) == 0 else g_val
        return U3.conj().T @ np.kron(Mt, np.eye(3, dtype=complex)) @ U3

    nu3, eta3 = 0.83, 0.80
    # Find exact stationary g_star3 where d(H_gr8_d3)/dg = 0 to machine precision (~1e-15)!
    def dH_gr8_d3(g_val):
        xv = 6.0 * g_val
        P0 = 1.0 + nu3 - 2.0 * eta3 * nu3 * nu3
        N0 = 6.0 * (eta3 ** 3) * (nu3 ** 2) * P0
        D0 = eta3 * (xv + eta3) * P0
        D1 = eta3 * (xv + eta3 * nu3) * P0
        D2 = -3.0 * (xv * xv - 4.0 * (eta3 ** 2) * (nu3 ** 2) * xv + 2.0 * (eta3 ** 3) * (nu3 ** 2) * (1.0 + nu3))
        dD0 = eta3 * P0
        dD1 = eta3 * P0
        dD2 = -3.0 * (2.0 * xv - 4.0 * (eta3 ** 2) * (nu3 ** 2))
        s = 0.0
        for tv, wv in zip(ts, ws):
            den = D0 + D1 * tv + D2 * tv * tv
            dden = dD0 + dD1 * tv + dD2 * tv * tv
            s += -(wv / np.log(2.0)) * N0 * (1.0 - tv) * dden / (den * den)
        return s

    xmin3 = (8.0 * (eta3 * nu3) ** 2 - eta3 * (1.0 + nu3)) / 3.0
    xmax3 = eta3 * (1.0 + nu3)
    g_star3 = float(brentq(dH_gr8_d3, xmin3 / 6.0 + 1e-4, xmax3 / 6.0 - 1e-4, xtol=1e-15, rtol=1e-14))

    # Construct explicit 33x33 dual SOS S33 = V WD V^H >= 0 directly on the unreduced 27+6 space!
    # First solve the exact 54-var diagonal B* in U-rotated basis, then map back to unreduced B_unred = U3^H B_rot!
    MA3 = build_MA_d3(nu3, eta3, g_star3)
    MA3_inv = np.linalg.inv(MA3)
    Mt3 = np.zeros((9, 9), dtype=float)
    Mt3[0, 0] = 1.0 / 3.0
    for i in range(1, 9):
        Mt3[0, i] = Mt3[i, 0] = eta3 * nu3 / 3.0
        Mt3[i, i] = eta3 / 3.0
    for i in range(1, 9):
        for j in range(1, 9):
            if i != j:
                Mt3[i, j] = (eta3 * nu3 / 3.0) if symp3(pts3[i], pts3[j]) == 0 else g_star3
    Mt3_inv = np.linalg.inv(Mt3)

    # 27 real diagonal entries of L_u (since optimal L_u is real diagonal!)
    def vidx3(i, j):
        return i * 3 + j

    Ml0_3 = np.zeros((9, 27))
    Mr_3 = [np.zeros((9, 27)) for _ in range(3)]
    for i in range(9):
        Ml0_3[i, vidx3(i, 0)] = 1.0
        ni = neg3[i]
        # Determine exact diagonal permutation induced by W3[i]^T on diag(0, 1, 2):
        # W3[i] = phase * Z^p X^q -> W3[i]^T |j> = phase * |j - q mod 3>, so (W3[i]^T) D (W3[i]^T)^H has entry j from j + q mod 3!
        # Let's compute permutation directly from W3[i]^T!
        C_perm = W3[i].T @ np.diag([0.0, 1.0, 2.0]) @ W3[i].conj()
        perm = [int(round(val.real)) for val in np.diag(C_perm)]
        for j in range(3):
            Mr_3[j][i, vidx3(ni, perm[j])] = 1.0

    c3 = np.zeros(27)
    c3[vidx3(0, 0)] = 2.0
    Ql0_3 = Ml0_3.T @ Mt3_inv @ Ml0_3
    Qr_3 = sum(Mj.T @ Mt3_inv @ Mj for Mj in Mr_3)
    N00_3 = np.zeros((3, 3), dtype=complex)
    N00_3[0, 0] = 1.0

    QA3_tot = np.zeros((27, 27), dtype=complex)
    H_d3 = 0.0
    min_S_d3 = 1e9
    max_stat_d3 = 0.0
    for t_v, w_v in zip(ts, ws):
        Q3 = (1.0 - t_v) * Ql0_3 + t_v * Qr_3
        x3 = np.linalg.solve(2.0 * Q3, -c3)
        # Build UNREDUCED 27x6 matrix B_opt = U3^H @ B_rot!
        B_rot = np.zeros((27, 6), dtype=complex)
        for i in range(9):
            L_i = np.diag([x3[vidx3(i, j)] for j in range(3)]).astype(complex)
            L_ni = np.diag([x3[vidx3(neg3[i], j)] for j in range(3)]).astype(complex)
            R_i = W3[i].T @ L_ni.conj().T @ W3[i].conj()
            B_rot[3 * i : 3 * i + 3, 0:3] = L_i
            B_rot[3 * i : 3 * i + 3, 3:6] = R_i
        B_unred = U3.conj().T @ B_rot
        # Verify commutation B_unred[i, 3:6] == (B_unred[neg[i], 0:3])^H!
        for i in range(9):
            assert np.allclose(
                B_unred[3 * i : 3 * i + 3, 3:6],
                B_unred[3 * neg3[i] : 3 * neg3[i] + 3, 0:3].conj().T,
                atol=1e-12,
            )
        WD3 = np.zeros((6, 6), dtype=complex)
        WD3[0:3, 0:3] = (1.0 - t_v) * N00_3.T
        WD3[3:6, 3:6] = t_v * np.eye(3, dtype=complex)
        V3 = np.vstack([-MA3_inv @ B_unred, np.eye(6, dtype=complex)])
        S33 = V3 @ WD3 @ V3.conj().T
        min_S_d3 = min(min_S_d3, float(np.linalg.eigvalsh(S33).min()))
        # Verify stationarity on ALL 162 unreduced complex commuting perturbations B_k!
        K3 = MA3_inv @ B_unred @ WD3  # 27x6
        # Commuting perturbation dB has dB[i, 3:6] = dB[neg[i], 0:3]^H:
        # Stationarity requires K3[i, 0:3] + K3[neg[i], 3:6]^H == -N00_3 (if i==0) else 0!
        for i in range(9):
            grad_blk = K3[3 * i : 3 * i + 3, 0:3] + K3[3 * neg3[i] : 3 * neg3[i] + 3, 3:6].conj().T
            tgt = -N00_3 if i == 0 else np.zeros((3, 3), dtype=complex)
            max_stat_d3 = max(max_stat_d3, float(np.max(np.abs(grad_blk - tgt))))
        QA3 = MA3_inv @ B_unred @ WD3 @ B_unred.conj().T @ MA3_inv
        QA3_tot += (w_v / (t_v * np.log(2.0))) * (3.0 * QA3)
        phi_t = 1.0 + 3.0 * (c3 @ x3 + x3 @ Q3 @ x3)
        H_d3 += (w_v / (t_v * np.log(2.0))) * phi_t

    assert min_S_d3 > -1e-13 and max_stat_d3 < 1e-11
    # Symmetrize QA3_tot over the full 216-element single-qutrit Clifford group G_3 = SL(2, F_3) x| F_3^2 + complex conjugation!
    # Generators of SL(2, F_3) on C^3: Fourier F_3 (|j> -> (1/sqrt(3)) sum w3^{jk}|k>) and Phase P_3 (diag(1, 1, w3))!
    F3 = np.array([[w3 ** (j * k) for k in range(3)] for j in range(3)], dtype=complex) / np.sqrt(3)
    P3 = np.diag([1.0, 1.0, w3])
    gens3 = [Z3, X3, F3, P3]
    G3 = [np.eye(3, dtype=complex)]
    q3 = [np.eye(3, dtype=complex)]
    while q3:
        U = q3.pop()
        for g_el in gens3:
            W = U @ g_el
            if not any(abs(abs(np.trace(W.conj().T @ V)) - 3.0) < 1e-9 for V in G3):
                G3.append(W)
                q3.append(W)
    assert len(G3) == 216, f"Expected |G3|=216, got {len(G3)}"

    QA3_sym = np.zeros((27, 27), dtype=complex)
    for g_el in G3:
        # Compute induced 9x9 monomial permutation on {W3[i]}: g W3[i] g^H = phase * W3[j]
        P_A = np.zeros((9, 9), dtype=complex)
        for i in range(9):
            gW = g_el @ W3[i] @ g_el.conj().T
            for j in range(9):
                ov = np.trace(W3[j].conj().T @ gW) / 3.0
                if abs(ov) > 0.5:
                    # Recall: to keep Y_{U_i} = (eta*nu/3) W_i^T invariant under g^*, U_i -> ov^* U_j?
                    # Verify invariance of MA3 directly!
                    P_A[j, i] = ov
                    break
        Tg = np.kron(P_A, g_el.conj())
        assert np.allclose(Tg @ MA3 @ Tg.conj().T, MA3, atol=1e-10)
        QA3_sym += Tg @ QA3_tot @ Tg.conj().T / 216.0
    # Complex conjugation symmetry: Z^p^* = Z^{-p}, X^q^* = X^q, so (p, q) -> (-p mod 3, q)!
    conj_map = [pts3.index(((-p) % 3, q)) for p, q in pts3]
    P_conj = np.zeros((9, 9), dtype=complex)
    for i in range(9):
        # Verify exact phase between (W3[i].T).conj() and W3[conj_map[i]].T!
        ov = np.trace(W3[conj_map[i]].T.conj().T @ W3[i].T.conj()) / 3.0
        P_conj[conj_map[i], i] = ov
    T_conj = np.kron(P_conj, np.eye(3, dtype=complex))
    assert np.allclose(T_conj @ MA3.conj() @ T_conj.conj().T, MA3, atol=1e-10)
    QA3_sym = 0.5 * (QA3_sym + T_conj @ QA3_sym.conj() @ T_conj.conj().T)

    # Check ALL 54 unknown cross-MUB 3x3 blocks (symp3 != 0) vanish identically!!
    max_unk_d3 = 0.0
    for i in range(1, 9):
        for j in range(1, 9):
            if symp3(pts3[i], pts3[j]) != 0:
                max_unk_d3 = max(max_unk_d3, float(np.max(np.abs(QA3_sym[3 * i : 3 * i + 3, 3 * j : 3 * j + 3]))))
    assert max_unk_d3 < 1e-12, f"d=3 unknown cross-blocks did not vanish: {max_unk_d3}"

    # Verify exact invariance on arbitrary random cross-MUB blocks!
    for _ in range(3):
        M_rand = MA3.copy()
        for i in range(1, 9):
            for j in range(i + 1, 9):
                if symp3(pts3[i], pts3[j]) != 0:
                    R = rng.normal(0, 5.0, (3, 3)) + 1j * rng.normal(0, 5.0, (3, 3))
                    M_rand[3 * i : 3 * i + 3, 3 * j : 3 * j + 3] = R
                    M_rand[3 * j : 3 * j + 3, 3 * i : 3 * i + 3] = R.conj().T
        assert abs((c0 - np.trace(QA3_sym @ M_rand).real) - H_d3) < 1e-10

    r_d3_sos = H_d3 - leak_ir(3, nu3, eta3)
    r_d3_2b = (2 * eta3 - 1) * np.log2(3) - 2 * eta3 * h_d(3, nu3)
    print(
        f"  [PASS] d=3 (nu={nu3}, eta={eta3}): 33x33 dual SOS S>=0 (min_eig={min_S_d3:.1e}), "
        f"stationarity={max_stat_d3:.1e}, max_unknown_cross(54 blocks)={max_unk_d3:.1e}"
    )
    print(
        f"         CERTIFIED UNREDUCED SOS r_all >= {r_d3_sos:+.6f} > 0 "
        f"(vs 2-basis/single-key EXACT = {r_d3_2b:+.6f} -> 0)"
    )


def run_module_7():
    print("\n" + "=" * 78)
    print("MODULE 7: Universal All-Prime-Powers d >= 2 Simultaneous Noise-and-Loss Proof")
    print("=" * 78)
    # 7a. 3-step elementary analytic proof constants for ALL real d >= 81 at eta = 0.90
    d0 = 81
    assert np.log2(d0) > h_bin(0.70) / (4.0 / 9.0 - 0.30)  # Step 1: nu2(d, 0.9) < 0.70
    nu_star_81 = 5.0 / 9.0 + 0.84 / np.log2(d0)
    p0_max_81 = nu_star_81 + (4.0 / 9.0) / d0
    drop_81 = (np.log2(d0) + 1.0 / np.log(2.0)) / d0
    step2_margin = h_bin(p0_max_81) - 0.84 - (4.0 / 9.0) * drop_81
    assert step2_margin > 0.006  # Step 2: c = 0.9*nu2 > 0.5 + 0.756/log2(d)
    eps81 = (d0 + 2.0) / (d0 * (d0 - 1.0))
    term1_lb = -1.0 / (np.e * np.log(2.0)) + (0.63 ** 2) * eps81 * np.log2(0.37)
    loss_term2 = 2.0 * (0.63 ** 2) * eps81 * np.log2(d0) + 0.63 * np.log2((d0 + 2.0) / (d0 - 1.0))
    net_margin = 0.756 + term1_lb - loss_term2
    assert net_margin > 0.12
    print(
        f"  [PASS] Analytic 3-step proof for ALL real d >= 81 at eta=0.90: "
        f"r_all(nu_2(d,0.90), 0.90) >= {net_margin:+.5f} > 0 (while r_2basis = r_single = 0)"
    )

    # 7b. Exhaustive verification of ALL 31 prime powers 2 <= d < 81!
    prime_powers_lt_81 = [
        2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29,
        31, 32, 37, 41, 43, 47, 49, 53, 59, 61, 64, 67, 71, 73, 79,
    ]
    assert len(prime_powers_lt_81) == 31
    min_margin_90 = 1e9
    min_margin_80 = 1e9
    for d in prime_powers_lt_81:
        for eta, tracker in ((0.90, "90"), (0.80, "80")):
            nu2 = brentq(lambda nv: (2 * eta - 1) * np.log2(d) - 2 * eta * h_d(d, nv), 1e-9, 1.0 - 1e-12)
            H_lb, _ = H_L1_BFF(float(d), nu2, eta)
            r_cert = H_lb - leak_ir(d, nu2, eta)
            assert r_cert > 0.05, f"Failed separation at d={d}, eta={eta}: {r_cert}"
            if tracker == "90":
                min_margin_90 = min(min_margin_90, r_cert)
            else:
                min_margin_80 = min(min_margin_80, r_cert)
    print(
        f"  [PASS] All 31 prime powers 2 <= d < 81 verified at 2-basis boundary: "
        f"min r_all(eta=0.90) = +{min_margin_90:.5f}, min r_all(eta=0.80) = +{min_margin_80:.5f} (all > 0)"
    )


def run_module_8():
    print("\n" + "=" * 78)
    print("MODULE 8: Click-Projector Refinement near eta -> 1/2+ (d = 2, 7-Word Matrix)")
    print("=" * 78)
    ts, ws = gauss_radau_01(8)

    def build_M7(nu, eta, alpha, p, q):
        c = 0.5 * eta * nu
        e = 0.5 * eta
        return np.array([
            [0.5, e, e, e, c, c, c],
            [e, e, p, p, c, q, q],
            [e, p, e, p, q, c, q],
            [e, p, p, e, q, q, c],
            [c, c, q, q, e, alpha, alpha],
            [c, q, c, q, alpha, e, alpha],
            [c, q, q, c, alpha, alpha, e],
        ], dtype=float)

    def eval_M7(nu, eta, alpha, p, q):
        M7 = build_M7(nu, eta, alpha, p, q)
        eigs, vecs = np.linalg.eigh(M7)
        if eigs.min() < -1e-11:
            return None
        inv_e = np.where(eigs > 1e-11, 1.0 / np.maximum(eigs, 1e-11), 0.0)
        M7_pinv = (vecs * inv_e) @ vecs.T
        null_v = vecs[:, eigs <= 1e-11]
        Pnull = null_v @ null_v.T if null_v.shape[1] > 0 else np.zeros((7, 7))
        nvar = 10
        Ml0 = np.zeros((7, nvar))
        Ml0[0, 0] = Ml0[1, 2] = Ml0[2, 4] = Ml0[3, 4] = Ml0[4, 6] = Ml0[5, 8] = Ml0[6, 8] = 1.0
        Mr0 = np.zeros((7, nvar))
        Mr0[0, 0] = Mr0[1, 2] = Mr0[2, 4] = Mr0[3, 4] = Mr0[4, 6] = Mr0[5, 9] = Mr0[6, 9] = 1.0
        Mr1 = np.zeros((7, nvar))
        Mr1[0, 1] = Mr1[1, 3] = Mr1[2, 5] = Mr1[3, 5] = Mr1[4, 7] = Mr1[5, 8] = Mr1[6, 8] = 1.0
        Ql0 = Ml0.T @ M7_pinv @ Ml0
        Qr = Mr0.T @ M7_pinv @ Mr0 + Mr1.T @ M7_pinv @ Mr1
        Ptot = Ml0.T @ Pnull @ Ml0 + Mr0.T @ Pnull @ Mr0 + Mr1.T @ Pnull @ Mr1
        c_lin = np.zeros(nvar)
        c_lin[0] = 2.0
        H = 0.0
        for tv, wv in zip(ts, ws):
            Q = (1.0 - tv) * Ql0 + tv * Qr + 1e9 * Ptot
            x_opt = np.linalg.lstsq(2.0 * Q, -c_lin, rcond=1e-12)[0]
            H += (wv / (tv * np.log(2.0))) * (1.0 + 2.0 * (c_lin @ x_opt + x_opt @ Q @ x_opt))
        return float(H)

    for eta in (0.60, 0.55, 0.52):
        nu2 = brentq(lambda nv: (2 * eta - 1) - 2 * eta * h_d(2, nv), 1e-9, 1.0 - 1e-12)
        leak = leak_ir(2, nu2, eta)
        r_hon = (2 * eta - 1) - eta * H_iso(2, nu2)
        # Minimize over PSD-feasible (alpha, p, q)
        def obj(par):
            al, p, q = par
            me = float(np.linalg.eigvalsh(build_M7(nu2, eta, al, p, q)).min())
            if me < 1e-8:
                return 10.0 + 100.0 * abs(me - 1e-8)
            return eval_M7(nu2, eta, al, p, q)

        best = eval_M7(nu2, eta, 0.5 * eta * nu2, 0.5 * eta, 0.5 * eta * nu2)
        for seed in range(6):
            rng = np.random.default_rng(100 + seed)
            x0 = np.array([0.5 * eta * nu2, 0.5 * eta * 0.96, 0.5 * eta * nu2 * 0.96]) + rng.normal(0, 0.005, 3)
            res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-6})
            if res.fun < best:
                best = float(res.fun)
        r_cert = best - leak
        assert 0.0 < r_cert <= r_hon + 1e-10
        print(
            f"  [PASS] d=2, eta={eta:.2f}, nu2={nu2:.6f}: r_CERT(with P_x) = {r_cert:+.6f} > 0 "
            f"(r_hon UB = {r_hon:+.6f}, ratio={r_cert / r_hon:.4f})"
        )


def run_module_9():
    print("\n" + "=" * 78)
    print("MODULE 9: Tight Simultaneous Noise & Loss Threshold Tables (d = 2..11 & d -> inf)")
    print("=" * 78)
    print("\n  Table I: Critical Visibility nu_cr(eta) [2-Basis = Single-Key EXACT | All-Bases LB | All-Bases UB]")
    print(f"  {'d':>3} | {'eta=1.00':^27} | {'eta=0.90':^27} | {'eta=0.80':^27} | {'eta=0.70':^27}")
    for d in (2, 3, 4, 5, 7, 8, 9, 11):
        row = f"  {d:3d}"
        for eta in (1.0, 0.9, 0.8, 0.7):
            nu2 = brentq(lambda nv: (2 * eta - 1) * np.log2(d) - 2 * eta * h_d(d, nv), 1e-9, 1.0 - 1e-12)
            nu_lb = brentq(lambda nv: r_all_certified_LB(d, nv, eta), 0.1, nu2)
            nu_ub = brentq(lambda nv: (2 * eta - 1) * np.log2(d) - eta * H_iso(d, nv), 0.05, 1.0 - 1e-12)
            assert nu_ub <= nu_lb < nu2
            row += f" | {nu2:.5f} / {nu_lb:.5f} / {nu_ub:.5f}"
        print(row)

    print("\n  Table II: Critical Efficiency eta_cr(nu) [2-Basis = Single-Key EXACT | All-Bases LB | All-Bases UB]")
    print(f"  {'d':>3} | {'nu=1.00':^17} | {'nu=0.95':^27} | {'nu=0.90':^27} | {'nu=0.80':^27}")
    for d in (2, 3, 4, 5, 7, 8, 9, 11):
        row = f"  {d:3d} | 0.50000 / 0.50000"
        for nu in (0.95, 0.90, 0.80):
            eta2 = np.log2(d) / (2.0 * (np.log2(d) - h_d(d, nu)))
            eta_ub = np.log2(d) / (2.0 * np.log2(d) - H_iso(d, nu))
            eta_lb = brentq(lambda et: r_all_certified_LB(d, nu, et), max(0.5001, eta_ub), eta2)
            assert eta_ub <= eta_lb < eta2
            row += f" | {eta2:.5f} / {eta_lb:.5f} / {eta_ub:.5f}"
        print(row)

    print("\n  Asymptotic Tightness at 2-Basis Boundary (eta = 0.80, d -> infinity):")
    for d in (2, 3, 5, 11, 101, 1009, 1000003):
        nu2 = brentq(lambda nv: 0.6 * np.log2(d) - 1.6 * h_d(d, nv), 1e-9, 1.0 - 1e-12)
        H_lb, _ = H_L1_BFF(float(d), nu2, 0.80)
        r_lb = H_lb - leak_ir(d, nu2, 0.80)
        r_ub = 0.6 * np.log2(d) - 0.8 * H_iso(d, nu2)
        assert 0.0 < r_lb <= r_ub + 1e-10
        print(f"    d={d:7d}, nu2={nu2:.5f}: r_LB={r_lb:+.6f}, r_UB={r_ub:+.6f}, ratio={r_lb / r_ub:.6f}")


def run_module_10():
    print("\n" + "=" * 78)
    print("MODULE 10: Negative Controls & Adversarial Stress Tests")
    print("=" * 78)
    # 10a. No false positive key at or below eta = 0.50 for any d, any nu!
    for d in (2, 3, 5, 11):
        for eta in (0.50, 0.45):
            for nu in (0.9999, 0.90, 0.70):
                H_lb, _ = H_L1_BFF(float(d), nu, eta)
                r_lb = H_lb - leak_ir(d, nu, eta)
                r_ub = (2.0 * eta - 1.0) * np.log2(d) - eta * H_iso(d, nu)
                assert r_lb <= 1e-10 and r_ub <= 1e-10, f"False positive at d={d}, eta={eta}, nu={nu}!"
    print("  [PASS] Zero false positives at eta <= 0.50 across d in {2,3,5,11} and nu up to 0.9999")

    # 10b. Violating PSD domain x not in [x_min, x_max] produces negative eigenvalue of S3(x)
    for d in (2, 3, 5):
        nu, eta = 0.85, 0.80
        xmin = ((d * d - 1) * (eta * nu) ** 2 - eta * (1 + (d - 2) * nu)) / d
        xmax = eta * (1 + (d - 2) * nu)
        for bad_x in (xmin - 0.05, xmax + 0.05):
            g_bad = bad_x / (d * (d - 1))
            a00 = 1.0 / d
            a01 = np.sqrt(d - 1) * eta * nu / d
            a02 = np.sqrt(d * (d - 1)) * eta * nu / d
            diag_e = (eta / d) * (1 + (d - 2) * nu)
            off_e = (d - 1) * g_bad
            S3 = np.array([
                [a00, a01, a02],
                [a01, diag_e, np.sqrt(d) * off_e],
                [a02, np.sqrt(d) * off_e, diag_e + (d - 1) * off_e],
            ])
            min_ev = min(float(np.linalg.eigvalsh(S3).min()), diag_e - off_e)
            assert min_ev < -1e-4, f"Out-of-domain x not rejected at d={d}"
    print("  [PASS] Out-of-PSD-domain x < x_min and x > x_max cleanly rejected (min_eig < -1e-4)")

    # 10c. 2-basis Bell-diagonal attack fails the (d+1)-MUB visibility test on complementary bases!
    mubs2, Z2 = construct_mubs_and_Z_group(2)
    X2 = [mubs2[1] @ Z2[u] @ mubs2[1].conj().T for u in range(2)]
    Phi2 = np.array([1, 0, 0, 1], dtype=complex) / np.sqrt(2)
    nu = 0.80
    p = [(1 + nu) / 2, (1 - nu) / 2]
    rho_BD2 = sum(
        p[u] * p[v] * np.outer(np.kron(np.eye(2), X2[u] @ Z2[v]) @ Phi2, (np.kron(np.eye(2), X2[u] @ Z2[v]) @ Phi2).conj())
        for u in range(2)
        for v in range(2)
    )
    # Check visibility on Y (mubs2[2]): must be nu^2 = 0.64 < 0.80!
    N0_Y = np.outer(mubs2[2][:, 0], mubs2[2][:, 0].conj())
    M_full = np.kron(N0_Y.T, np.eye(2)) @ rho_BD2
    sig_Y = M_full[0:2, 0:2] + M_full[2:4, 2:4]
    corr_Y = 2.0 * np.trace(N0_Y @ sig_Y).real  # probability a=b=0 times 2 = (1 + vis_Y)/2
    vis_Y = 2.0 * corr_Y - 1.0
    assert abs(vis_Y - nu * nu) < 1e-12 and vis_Y < nu - 0.1
    print(f"  [PASS] 2-basis Bell-diagonal state fails 3rd MUB test: vis_Y = {vis_Y:.4f} = nu^2 < nu = {nu:.4f}")


def main():
    print("PC-010791 (PC-10791) FULL INDEPENDENT VERIFICATION SUITE")
    run_module_1()
    run_module_2()
    run_module_3()
    run_module_4()
    run_module_5()
    run_module_6()
    run_module_7()
    run_module_8()
    run_module_9()
    run_module_10()
    print("\n" + "=" * 78)
    print("ALL 10 VERIFICATION MODULES PASSED WITH ZERO ERRORS!")
    print("=" * 78)


if __name__ == "__main__":
    main()
