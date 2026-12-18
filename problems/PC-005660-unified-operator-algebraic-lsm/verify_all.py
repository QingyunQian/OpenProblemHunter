#!/usr/bin/env python3
"""
Standalone verification suite for PC-005660:
Unified operator-algebraic framework for anomaly-enforced and anomaly-free
symmetry-sector Lieb-Schultz-Mattis (LSM) constraints on bosonic spin chains.

Verifies:
  Suite 1 (Tier 1A): Twisted H^3_phi(G; U(1)) anomaly cocycles, antiunitary
                     complex conjugation, GNVW shift compensation on doubled
                     chains, slant products, topological invariants, and
                     FDLU/UAL invariance (Kramers doublet Z_2^T x Z, chiral
                     antiunitary translation Z_2^x x Z_2^z x Z^T, and non-on-site
                     unitary CZX Z_2 anomaly).
  Suite 2 (Tier 1B + Tier 2): On-site U(1) x Z_L fractional charge per cell,
                     large-gauge twist commutation W_L^dag T_L W_L = e^{-2pi i Q_L/L} T_L,
                     Heisenberg AFM and Neel cat states at nu = 1/2, integer-filling
                     AKLT spin-1 chain (exact MPS half-chain U(1) quantization &
                     interval charge character), and sub-extensive q(L) = 1 W-state
                     witness separating S_UAL from S_split.
  Suite 3 (Tier 2):  Nonzero momentum e^{iP_L} != 1 obstruction on finite periodic
                     rings, exact FDLU causal split Z_L = Z_{L,cut} Z_{L,bulk} and
                     exact Schmidt factorization, L = 2 singlet sharpness witness,
                     elementary pure-state Schmidt stability Lemma U4, UAL
                     interaction-picture boundary factorization Lemma U3, and
                     bonus discrete Z_n x Z_L twist identity.
"""

from __future__ import annotations

import itertools
import math
import sys
import numpy as np
from scipy.linalg import expm, svd
from scipy.sparse import csr_matrix, kron as sp_kron, eye as sp_eye
from scipy.sparse.linalg import eigsh


TOL = 1e-11


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"FAILED: {msg}")
    print(f"  [PASS] {msg}")


# =============================================================================
# Helper utilities for finite periodic bosonic spin chains
# =============================================================================

I2 = np.eye(2, dtype=complex)
SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
CZ = np.diag([1.0, 1.0, 1.0, -1.0]).astype(complex)


def kron_list(mats: list[np.ndarray]) -> np.ndarray:
    out = np.array([[1.0 + 0j]])
    for m in mats:
        out = np.kron(out, m)
    return out


def embed_single_site(op: np.ndarray, site: int, L: int, d: int = 2) -> np.ndarray:
    mats = [np.eye(d, dtype=complex) for _ in range(L)]
    mats[site % L] = op
    return kron_list(mats)


def embed_two_site(op2: np.ndarray, s1: int, s2: int, L: int, d: int = 2) -> np.ndarray:
    """Embed a two-site operator acting on ordered pair (s1, s2) into (C^d)^{otimes L}."""
    s1 %= L
    s2 %= L
    assert s1 != s2
    dim = d ** L
    op2_t = op2.reshape(d, d, d, d)
    # Build via tensor contraction on basis states
    psi = np.eye(dim, dtype=complex).reshape([d] * L + [dim])
    # Move axes s1, s2 to front
    perm = [s1, s2] + [i for i in range(L) if i not in (s1, s2)] + [L]
    inv_perm = np.argsort(perm)
    psi_p = np.transpose(psi, perm).reshape(d * d, -1)
    out_p = (op2 @ psi_p).reshape([d] * L + [dim])
    out = np.transpose(out_p, inv_perm).reshape(dim, dim)
    return out


def ring_translation_matrix(L: int, d: int = 2) -> np.ndarray:
    """
    Canonical bosonic cyclic right-shift operator T_L on (C^d)^{otimes L}:
      T_L |a_0, a_1, ..., a_{L-1}> = |a_{L-1}, a_0, ..., a_{L-2}>.
    Satisfies T_L O_x T_L^{-1} = O_{x+1 mod L} and T_L^L = I.
    """
    dim = d ** L
    T = np.zeros((dim, dim), dtype=complex)
    for idx in range(dim):
        # Decode base-d digits (a_0, ..., a_{L-1})
        digits = []
        tmp = idx
        for _ in range(L):
            digits.append(tmp % d)
            tmp //= d
        digits.reverse()
        shifted = [digits[-1]] + digits[:-1]
        out_idx = 0
        for dig in shifted:
            out_idx = out_idx * d + dig
        T[out_idx, idx] = 1.0
    return T


def ring_translation_apply(psi: np.ndarray, L: int, d: int = 2, shift: int = 1) -> np.ndarray:
    """Apply T_L^{shift} to statevector psi on (C^d)^{otimes L}."""
    shift %= L
    if shift == 0:
        return psi.copy()
    arr = psi.reshape([d] * L)
    # T_L moves site x to site x+1, so new axis x comes from old axis (x - shift) mod L
    axes = [(x - shift) % L for x in range(L)]
    return np.transpose(arr, axes).reshape(-1)


def reduced_density_matrix(psi: np.ndarray, keep: list[int], L: int, d: int = 2) -> np.ndarray:
    keep = [k % L for k in keep]
    trace_out = [i for i in range(L) if i not in keep]
    arr = psi.reshape([d] * L)
    arr = np.transpose(arr, keep + trace_out).reshape(d ** len(keep), d ** len(trace_out))
    return arr @ arr.conj().T


def von_neumann_entropy(rho: np.ndarray) -> float:
    evals = np.linalg.eigvalsh(rho)
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log(evals)))


def trace_norm(mat: np.ndarray) -> float:
    return float(np.sum(svd(mat, compute_uv=False)))


def partial_trace_operator(op: np.ndarray, keep: list[int], L: int, d: int = 2) -> np.ndarray:
    """Conditional expectation E_{keep^c}(op) in the normalized tracial state, embedded back."""
    keep = sorted([k % L for k in keep])
    trace_out = [i for i in range(L) if i not in keep]
    dim_out = d ** len(trace_out)
    arr = op.reshape([d] * (2 * L))
    perm = keep + trace_out + [L + k for k in keep] + [L + t for t in trace_out]
    arr_p = np.transpose(arr, perm).reshape(d ** len(keep), dim_out, d ** len(keep), dim_out)
    traced = np.einsum("aibi->ab", arr_p) / dim_out
    # Re-embed with identity on trace_out
    full_p = np.einsum("ab,ij->aibj", traced, np.eye(dim_out, dtype=complex)).reshape([d] * (2 * L))
    inv_perm = np.argsort(perm)
    return np.transpose(full_p, inv_perm).reshape(d ** L, d ** L)


# =============================================================================
# SUITE 1: Twisted H^3_phi(G; U(1)) Anomaly, Antiunitary Elements & GNVW Index
# =============================================================================

def run_suite_1() -> None:
    print("\n=== SUITE 1: Twisted H^3_phi(G; U(1)) Anomaly & GNVW Compensation ===")

    # --- 1a. Kramers doublet vs singlet: G = Z_2^T x Z ---
    # Elements represented as (t, n) with t in {0, 1}, n in {-1, 0, 1, 2} (truncated Z window
    # sufficient to check all 3-cocycle and 4-cocycle identities on generators).
    # For spin-1/2: rho(0) = I_2, rho(1) = i * sigma_y (real!), theta(1) = K (complex conjugation).
    # Check rho(1) * conj(rho(1)) = (i sigma_y)^2 = -I_2 -> eta(T, T) = -1.
    # For spin-1:   rho(0) = I_3, rho(1) = exp(-i pi S_y) (real orthogonal, square = +I_3) -> eta(T, T) = +1.
    for label, rho_T, expected_eta_TT in [
        ("spin-1/2 Kramers doublet (anomalous)", 1j * SY, -1.0),
        ("spin-1 Kramers singlet (anomaly-free)", expm(-1j * np.pi * np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]], dtype=complex) / math.sqrt(2)), +1.0),
    ]:
        d = rho_T.shape[0]
        Id = np.eye(d, dtype=complex)

        def rho(t: int) -> np.ndarray:
            return Id if (t % 2 == 0) else rho_T

        # Verify projective relation rho(t1) * (theta(t1) |> rho(t2)) = eta(t1, t2) * rho(t1 + t2)
        def eta_proj(t1: int, t2: int) -> complex:
            r2 = rho(t2).conj() if (t1 % 2 == 1) else rho(t2)
            prod = rho(t1) @ r2
            target = rho((t1 + t2) % 2)
            ratio = (prod @ target.conj().T)[0, 0]
            assert np.allclose(prod, ratio * target, atol=TOL)
            return complex(ratio)

        check(abs(eta_proj(1, 1) - expected_eta_TT) < TOL,
              f"1a ({label}): projective phase eta(T, T) = {expected_eta_TT:+.0f}")

        # Direct microscopic extraction of half-chain fusion unitaries V((t1, n1), (t2, n2))
        # on the GNVW-compensated doubled chain (Liu-Yi-Zou Sec. IV.B):
        # alpha'_{>=0}(t, n) = (S~_+ S_+)^n o (prod_{j>=1} Ad_{rho_j^{-1}(t)} theta_j(t) otimes theta_j(t)).
        # For n1, n2 in {0, 1} we check explicitly on a 6-site finite window j = 0,1,2,3,4,5
        # (doubled: 2 copies of site j) that:
        #   V((t1, n1), (t2, n2)) = prod_{j=0}^{n2-1} (rho_j^{-1}(t1) otimes I)  [for n2 >= 0]
        #Wait: let's verify the EXACT operator conjugation identity on sites j=0,1,2,3!
        # Let's build the doubled-site half-chain swap S~_+ S_+ on sites j=0,1,2,3 (4 sites, d=2 for spin-1/2).
        if d == 2:
            # Explicit matrix-algebra verification of the GNVW-compensated half-chain swap circuit
            # on a 4-site doubled window (sites j = 0, 1, 2, 3; copy 1 at indices 0..3, copy 2 at indices 4..7):
            # S_+ swaps (1, j) <-> (2, j) for j = 0, 1, 2, 3.
            # S~_+ swaps (2, j) <-> (1, j+1) for j = 0, 1, 2 (leaving (1, 0) and (2, 3) fixed on the window).
            # Then (S~_+ S_+) maps:
            #   (1, 0) -> (1, 1), (1, 1) -> (1, 2), (1, 2) -> (1, 3),
            #   (2, 1) -> (2, 0), (2, 2) -> (2, 1), (2, 3) -> (2, 2),
            #   (2, 0) -> (1, 0)  [turnaround at the boundary j = 0!].
            # With alpha'_{>=0}(t, 0) = prod_{j>=1} (Ad_{rho_j^{-1}(t)} K_j^t otimes K_j^t) o (K_0^t otimes K_0^t)
            # (following Liu-Yi-Zou Eq. (4.19), acting with rho^{-1} on j >= 1 and trivial on j = 0),
            # we verify on EVERY Pauli operator O supported on sites (1, 0), (1, 1), (2, 0), (2, 1) that:
            #   alpha'_{>=0}(T, 0) o alpha'_{>=0}(e, 1)(O) = Ad_{V} o alpha'_{>=0}(T, 1)(O)
            # with V = rho_1^{-1}(T) otimes I (acting on copy 1, site j = 1)!
            N_dbl = 8  # 0..3 = copy 1 sites 0..3; 4..7 = copy 2 sites 0..3
            SWAP2 = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)
            S_plus = np.eye(2 ** N_dbl, dtype=complex)
            for j in range(4):
                S_plus = S_plus @ embed_two_site(SWAP2, j, 4 + j, N_dbl)
            Stilde_plus = np.eye(2 ** N_dbl, dtype=complex)
            for j in range(3):
                Stilde_plus = Stilde_plus @ embed_two_site(SWAP2, 4 + j, j + 1, N_dbl)
            U_shift = Stilde_plus @ S_plus
            R_inv_ge1 = np.eye(2 ** N_dbl, dtype=complex)
            for j in (1, 2, 3):
                R_inv_ge1 = R_inv_ge1 @ embed_single_site(rho_T.conj().T, j, N_dbl)
            V_T0_e1 = embed_single_site(rho_T.conj().T, 1, N_dbl)

            def apply_alpha_ge0(t: int, n: int, op: np.ndarray) -> np.ndarray:
                out = op.copy()
                if t % 2 == 1:
                    out = R_inv_ge1 @ out.conj() @ R_inv_ge1.conj().T
                if n == 1:
                    out = U_shift @ out @ U_shift.conj().T
                return out

            max_fusion_err = 0.0
            for site_idx in (0, 1, 4, 5):  # copy 1 sites 0,1 and copy 2 sites 0,1 (away from far right end j=3)
                for pauli in (SX, SY, SZ):
                    O_op = embed_single_site(pauli, site_idx, N_dbl)
                    # Check V((T,0), (e,1)) = rho_1^{-1}(T):
                    lhs1 = apply_alpha_ge0(1, 0, apply_alpha_ge0(0, 1, O_op))
                    rhs1 = V_T0_e1 @ apply_alpha_ge0(1, 1, O_op) @ V_T0_e1.conj().T
                    max_fusion_err = max(max_fusion_err, float(np.linalg.norm(lhs1 - rhs1)))
                    # Check V((e,1), (T,0)) = I:
                    lhs2 = apply_alpha_ge0(0, 1, apply_alpha_ge0(1, 0, O_op))
                    rhs2 = apply_alpha_ge0(1, 1, O_op)
                    max_fusion_err = max(max_fusion_err, float(np.linalg.norm(lhs2 - rhs2)))
            check(max_fusion_err < TOL,
                  f"1a ({label}): doubled-chain GNVW swap circuit S~_+ S_+ yields exact fusion unitary V((T,0),(e,1)) = rho_1^{{-1}}(T) (err={max_fusion_err:.2e})")

        # Explicit 3-cocycle from V((t1, n1), (t2, n2)) for general n1, n2 in Z (restricted to window)
        # Using the convention prod_{j>=0} in alpha'_{>=0}(t,0), S~_+ S_+ moves (1,0)->(1,1) and (2,0)->(1,0).
        # Then for all n1, n2 >= 0, V((t1, n1), (t2, n2)) acts on sites (1, 0), ..., (1, n2-1) by rho(t1)^{-1}.
        # Check on single site for slant product:
        #   V((t1,0),(t2,0)) = I,  V((t1,1),(t2,0)) = I,  V((t1,0),(t2,1)) = rho(t1)^{-1}
        # Evaluate twisted 3-cocycle omega((t1,n1),(t2,n2),(t3,n3)) = eta_proj(t1, t2)^{n3}:
        def omega_3(g1, g2, g3) -> complex:
            t1, n1 = g1
            t2, n2 = g2
            t3, n3 = g3
            return eta_proj(t1, t2) ** n3

        def act_g(g, val: complex) -> complex:
            return val.conjugate() if (g[0] % 2 == 1) else val

        def mul_g(g1, g2):
            return ((g1[0] + g2[0]) % 2, g1[1] + g2[1])

        # Verify twisted 3-cocycle equation (tilde_delta^(4) omega)(g1, g2, g3, g4) = 1
        elems = [(t, n) for t in (0, 1) for n in (-1, 0, 1)]
        max_cocycle_err = 0.0
        for g1, g2, g3, g4 in itertools.product(elems, repeat=4):
            num = act_g(g1, omega_3(g2, g3, g4)) * omega_3(g1, g2, g3) * omega_3(g1, mul_g(g2, g3), g4)
            den = omega_3(mul_g(g1, g2), g3, g4) * omega_3(g1, g2, mul_g(g3, g4))
            max_cocycle_err = max(max_cocycle_err, abs(num / den - 1.0))
        check(max_cocycle_err < TOL,
              f"1a ({label}): twisted 3-cocycle eq verified on {len(elems)**4} 4-tuples (max err={max_cocycle_err:.2e})")

        # Verify slant product (omega / [1])(T, T) and gauge invariance under random twisted coboundaries
        rng = np.random.default_rng(42)
        lam = {pair: np.exp(1j * rng.uniform(0, 2 * np.pi)) for pair in itertools.product(elems, repeat=2)}

        def omega_gauged(g1, g2, g3) -> complex:
            # Need pairs in range; restrict to elements whose products lie in elems
            cob = (act_g(g1, lam[(g2, g3)]) * lam[(g1, mul_g(g2, g3))]) / (lam[(g1, g2)] * lam[(mul_g(g1, g2), g3)])
            return omega_3(g1, g2, g3) * cob

        def slant_TT(om) -> complex:
            e1 = (0, 1)
            T0 = (1, 0)
            # (om/[1])(T, T) * (om/[1])(e, e) is gauge invariant in H^2_phi(Z_2^T; U(1))!
            def sl(a, b):
                return (om(e1, a, b) * om(a, b, e1)) / om(a, e1, b)
            return sl(T0, T0) * sl((0, 0), (0, 0))

        inv_orig = slant_TT(omega_3)
        # Note: for coboundary gauge test, enlarge lam domain to cover sums up to n in [-2, 2]
        elems_big = [(t, n) for t in (0, 1) for n in range(-3, 4)]
        lam_big = {pair: np.exp(1j * rng.uniform(0, 2 * np.pi)) for pair in itertools.product(elems_big, repeat=2)}

        def omega_gauged_big(g1, g2, g3) -> complex:
            cob = (act_g(g1, lam_big[(g2, g3)]) * lam_big[(g1, mul_g(g2, g3))]) / (lam_big[(g1, g2)] * lam_big[(mul_g(g1, g2), g3)])
            return omega_3(g1, g2, g3) * cob

        inv_gauged = slant_TT(omega_gauged_big)
        check(abs(inv_orig - expected_eta_TT) < TOL and abs(inv_gauged - expected_eta_TT) < TOL,
              f"1a ({label}): slant invariant = {inv_orig.real:+.6f} (gauged={inv_gauged.real:+.6f})")

    # --- 1b. Chiral spin chain with antiunitary translation: G = Z_2^x x Z_2^z x Z^T ---
    # Liu-Yi-Zou Eq. (7.7) and Appendix D Eq. (D.1):
    # omega((x1,z1,n1),(x2,z2,n2),(x3,z3,n3)) = (-1)^{(x1*z2 + n1*n2)*n3} for half-integer S.
    def chiral_omega(g1, g2, g3, half_int: bool) -> complex:
        if not half_int:
            return 1.0 + 0j
        x1, z1, n1 = g1
        x2, z2, n2 = g2
        x3, z3, n3 = g3
        return (-1.0) ** (((x1 * z2 + n1 * n2) * n3) % 2) + 0j

    def chiral_mul(g1, g2):
        return ((g1[0] + g2[0]) % 2, (g1[1] + g2[1]) % 2, g1[2] + g2[2])

    def chiral_act(g, val: complex) -> complex:
        return val.conjugate() if (g[2] % 2 == 1) else val

    def chiral_top_inv(om) -> complex:
        e = (0, 0, 0)
        X = (1, 0, 0)
        Z = (0, 1, 0)
        XZ = (1, 1, 0)
        T2 = (0, 0, 1)
        part1 = (om(T2, X, Z) * om(X, Z, T2)) / om(X, T2, Z)
        part2 = om(Z, T2, X) / (om(T2, Z, X) * om(Z, X, T2))
        part3 = om(X, XZ, X) * om(X, X, Z) * om(Z, X, X) * om(Z, e, Z)
        return part1 * part2 * part3

    rng = np.random.default_rng(123)
    chiral_dom = [(x, z, n) for x in (0, 1) for z in (0, 1) for n in range(-3, 4)]
    lam_c = {pair: np.exp(1j * rng.uniform(0, 2 * np.pi)) for pair in itertools.product(chiral_dom, repeat=2)}

    for half_int, expected in [(True, -1.0), (False, +1.0)]:
        om_raw = lambda a, b, c: chiral_omega(a, b, c, half_int)
        om_cob = lambda a, b, c: om_raw(a, b, c) * (
            chiral_act(a, lam_c[(b, c)]) * lam_c[(a, chiral_mul(b, c))]
        ) / (lam_c[(a, b)] * lam_c[(chiral_mul(a, b), c)])

        # Verify 4-cocycle condition on generators and small elements
        small = [(x, z, n) for x in (0, 1) for z in (0, 1) for n in (0, 1)]
        max_err = 0.0
        for g1, g2, g3, g4 in itertools.product(small, repeat=4):
            num = chiral_act(g1, om_raw(g2, g3, g4)) * om_raw(g1, g2, g3) * om_raw(g1, chiral_mul(g2, g3), g4)
            den = om_raw(chiral_mul(g1, g2), g3, g4) * om_raw(g1, g2, chiral_mul(g3, g4))
            max_err = max(max_err, abs(num / den - 1.0))
        I_raw = chiral_top_inv(om_raw)
        I_cob = chiral_top_inv(om_cob)
        tag = "S=1/2" if half_int else "S=1"
        check(max_err < TOL and abs(I_raw - expected) < TOL and abs(I_cob - expected) < TOL,
              f"1b chiral ({tag}): 3-cocycle err={max_err:.2e}, I[omega]={I_raw.real:+.6f}, I[omega*d(lam)]={I_cob.real:+.6f}")

    # --- 1c. Unitary non-on-site CZX Z_2 anomaly (GNVW index 0, H^3(Z_2; U(1)) = Z_2) ---
    # On an open chain of L=6 sites (representing sites 0..5 of the right half-chain):
    # U_CZX^+ = (prod_{j=0}^{L-1} X_j) * (prod_{j=0}^{L-2} CZ_{j, j+1}).
    # Wait: compute (U_CZX^+)^2 directly as a matrix!
    # Since X_j X_{j+1} CZ_{j, j+1} X_j X_{j+1} = Z_j Z_{j+1} CZ_{j, j+1} * (-1)?
    # Let's compute directly: X otimes X @ CZ @ X otimes X = diag(-1, 1, 1, 1) = - Z_0 Z_1 CZ!
    # Multiplying across j=0..L-2: interior Z_j cancel in pairs, leaving Z_0 * Z_{L-1} * (-1)^{L-1}!
    # Thus at the left boundary (site 0, ignoring the distant right cut L-1):
    # alpha_{>=0}(g)^2 = Ad_{V(g, g)} with V(g, g) = Z_0 (up to the far right end Z_{L-1})!
    # And alpha_{>=0}(g)(Z_0) = X_0 Z_0 X_0 = -Z_0, so:
    # omega(g, g, g) = V(g, g) * alpha_{>=0}(g)(V(g, g))^{-1} = Z_0 * (-Z_0)^{-1} = -I !!
    L_czx = 6
    U_X = kron_list([SX] * L_czx)
    U_CZ = np.eye(2 ** L_czx, dtype=complex)
    for j in range(L_czx - 1):
        U_CZ = U_CZ @ embed_two_site(CZ, j, j + 1, L_czx)
    U_half = U_X @ U_CZ
    # Compute U_half^2 explicitly:
    sq = U_half @ U_half
    Z0 = embed_single_site(SZ, 0, L_czx)
    Z_end = embed_single_site(SZ, L_czx - 1, L_czx)
    # Check sq = (-1)^{L_czx - 1} Z_0 Z_{L-1}
    expected_sq = ((-1.0) ** (L_czx - 1)) * (Z0 @ Z_end)
    check(np.allclose(sq, expected_sq, atol=TOL),
          "1c CZX Z_2: exact half-chain square (U_CZX^+)^2 = (-1)^{L-1} Z_0 Z_{L-1}")
    # Extract left-boundary fusion unitary V_0(g, g) = Z_0 and compute omega(g, g, g):
    # alpha_{>=0}(g)(Z_0) = U_half @ Z_0 @ U_half^dag
    alpha_Z0 = U_half @ Z0 @ U_half.conj().T
    omega_ggg_mat = Z0 @ np.linalg.inv(alpha_Z0)
    check(np.allclose(omega_ggg_mat, -np.eye(2 ** L_czx), atol=TOL),
          "1c CZX Z_2: microscopic 3-cocycle omega(g, g, g) = -1 (nontrivial in H^3(Z_2; U(1)))")

    # Verify invariance of omega(g, g, g) under conjugation by a random local unitary FDLU W
    # supported near the boundary (sites 0, 1, 2):
    rng = np.random.default_rng(7)
    H_rand = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    H_rand = (H_rand + H_rand.conj().T) / 2
    W_loc = np.kron(expm(-1j * H_rand), np.eye(2 ** (L_czx - 3), dtype=complex))
    U_half_conj = W_loc @ U_half @ W_loc.conj().T
    V_conj = W_loc @ Z0 @ W_loc.conj().T
    alpha_V_conj = U_half_conj @ V_conj @ U_half_conj.conj().T
    omega_ggg_conj = V_conj @ np.linalg.inv(alpha_V_conj)
    check(np.allclose(omega_ggg_conj, -np.eye(2 ** L_czx), atol=TOL),
          "1c CZX Z_2: omega(g, g, g) = -1 invariant under local unitary conjugation")


# =============================================================================
# SUITE 2: U(1) x Z_L Fractional Charge per Cell & Weak-* Blindness Witness
# =============================================================================

def run_suite_2() -> None:
    print("\n=== SUITE 2: U(1) x Z_L Fractional Filling, Large-Gauge Twist & AKLT Control ===")

    # --- 2a. Exact large-gauge commutation W_L^dag T_L W_L = e^{-2pi i Q_L / L} T_L ---
    q0 = np.diag([1.0, 0.0]).astype(complex)  # integer spectrum {0, 1}
    for L in (4, 5, 6, 8):
        T_L = ring_translation_matrix(L, d=2)
        Q_L = sum(embed_single_site(q0, x, L) for x in range(L))
        ramp = sum((2.0 * np.pi * x / L) * embed_single_site(q0, x, L) for x in range(L))
        W_L = np.diag(np.exp(1j * np.diag(ramp)))
        lhs = W_L.conj().T @ T_L @ W_L
        rhs = np.diag(np.exp(-1j * (2.0 * np.pi / L) * np.diag(Q_L))) @ T_L
        check(np.allclose(lhs, rhs, atol=TOL),
              f"2a (L={L}): exact operator identity W_L^dag T_L W_L = exp(-2pi i Q_L / L) T_L")

    # --- 2b. Heisenberg spin-1/2 AFM ground state (nu = 1/2) vs integer-filling controls ---
    for L in (6, 8, 10):
        # Build sparse Heisenberg AFM Hamiltonian H = sum_x (S_x . S_{x+1})
        dim = 2 ** L
        sp_I = sp_eye(2, format="csr", dtype=complex)
        sp_sx = csr_matrix(SX)
        sp_sy = csr_matrix(SY)
        sp_sz = csr_matrix(SZ)

        def sp_pair(opA, opB, i, j):
            mats = [sp_I] * L
            mats[i % L] = opA
            mats[j % L] = opB
            out = mats[0]
            for m in mats[1:]:
                out = sp_kron(out, m, format="csr")
            return out

        H = csr_matrix((dim, dim), dtype=complex)
        for x in range(L):
            H = H + 0.25 * (
                sp_pair(sp_sx, sp_sx, x, x + 1)
                + sp_pair(sp_sy, sp_sy, x, x + 1)
                + sp_pair(sp_sz, sp_sz, x, x + 1)
            )
        evals, evecs = eigsh(H, k=2, which="SA")
        psi0 = evecs[:, 0]
        # Verify uniqueness on finite even L (Marshall sign rule: unique singlet)
        gap = float(evals[1] - evals[0])
        assert gap > 1e-4

        # Compute exact charge q(L) = <psi0| Q_L |psi0> and momentum e^{i P_L} = <psi0| T_L |psi0>
        # Diagonal Q_L in computational basis = number of 0-bits (spin-up)
        idx = np.arange(dim)
        # Count number of 0-bits in L-bit representation
        ones = np.zeros(dim, dtype=int)
        for b in range(L):
            ones += (idx >> b) & 1
        q_diag = L - ones  # q_x = (1 + sigma_z)/2 = 1 for |0>, 0 for |1>
        q_mean = float(np.sum(np.abs(psi0) ** 2 * q_diag))
        q_var = float(np.sum(np.abs(psi0) ** 2 * (q_diag - q_mean) ** 2))
        T_psi0 = ring_translation_apply(psi0, L, d=2, shift=1)
        chi_P = complex(np.vdot(psi0, T_psi0))
        zeta_L = complex(np.sum(np.abs(psi0) ** 2 * np.exp(1j * 2.0 * np.pi * q_diag / L)))

        # Apply large-gauge twist W_L to psi0
        ramp_diag = np.zeros(dim, dtype=float)
        for x in range(L):
            # Bit corresponding to site x is bit (L - 1 - x)
            q_x_bit = 1 - ((idx >> (L - 1 - x)) & 1)
            ramp_diag += (2.0 * np.pi * x / L) * q_x_bit
        W_diag = np.exp(1j * ramp_diag)
        psi_twisted = W_diag * psi0
        T_psi_tw = ring_translation_apply(psi_twisted, L, d=2, shift=1)
        chi_P_twisted = complex(np.vdot(psi_twisted, T_psi_tw))

        expected_P = -1.0 if ((L // 2) % 2 == 1) else +1.0
        check(
            abs(q_mean - L / 2) < TOL
            and q_var < TOL
            and abs(zeta_L - (-1.0)) < TOL
            and abs(chi_P - expected_P) < TOL
            and abs(chi_P_twisted - chi_P * zeta_L.conjugate()) < TOL
            and (abs(chi_P - 1.0) > 0.5 or abs(chi_P_twisted - 1.0) > 0.5),
            f"2b AFM (L={L}, nu=1/2): q={q_mean:.1f}, zeta_L={zeta_L.real:+.4f}, "
            f"e^(iP)={chi_P.real:+.4f}, e^(iP_twisted)={chi_P_twisted.real:+.4f}"
        )

    # --- 2c. Sub-extensive q(L) = 1 single-magnon W-state witness (S_UAL subsetneq S_split) ---
    # |psi_L^{(1, pi)}> = (1/sqrt(L)) sum_{x=0}^{L-1} (-1)^x |...0 1_x 0...>  (q_x = 1 on |1>, 0 on |0>)
    # Exact analytic formulas + direct statevector check for L=6, 8, 10, 12:
    for L in (6, 8, 10, 12):
        dim = 2 ** L
        psi_W = np.zeros(dim, dtype=complex)
        for x in range(L):
            basis_idx = 1 << (L - 1 - x)  # site x is |1>, all others |0>
            psi_W[basis_idx] = ((-1.0) ** x) / math.sqrt(L)
        # Check T_L |psi_W> = -|psi_W>
        T_psi_W = ring_translation_apply(psi_W, L, d=2, shift=1)
        chi_P = complex(np.vdot(psi_W, T_psi_W))
        # Check total charge q(L) = 1 (using q_x = |1><1|_x)
        idx = np.arange(dim)
        ones = np.zeros(dim, dtype=int)
        for b in range(L):
            ones += (idx >> b) & 1
        zeta_L = complex(np.sum(np.abs(psi_W) ** 2 * np.exp(1j * 2.0 * np.pi * ones / L)))
        # Reduced density matrix on 2-site block [0, 1] vs product state |00><00|
        rho_01 = reduced_density_matrix(psi_W, [0, 1], L, d=2)
        proj_00 = np.zeros((4, 4), dtype=complex)
        proj_00[0, 0] = 1.0
        dist_01 = trace_norm(rho_01 - proj_00)
        # Entanglement entropy across half-ring [0, L//2 - 1]
        rho_half = reduced_density_matrix(psi_W, list(range(L // 2)), L, d=2)
        S_half = von_neumann_entropy(rho_half)
        # Connected correlation <sigma_0^+ sigma_{L/2}^-> = (-1)^{L/2} / L
        # Check directly:
        splus = np.array([[0, 1], [0, 0]], dtype=complex)
        sminus = np.array([[0, 0], [1, 0]], dtype=complex)
        # Apply splus at 0 and sminus at L//2? On |1> at x, sigma^- |1> = |0>, sigma^+ |0> = |1>
        # So <psi_W | |1><0|_0 |0><1|_{L/2} | psi_W> = (-1)^{L/2} / L
        corr = abs(psi_W[1 << (L - 1)].conjugate() * psi_W[1 << (L - 1 - L // 2)])
        check(
            abs(chi_P - (-1.0)) < TOL
            and abs(zeta_L - np.exp(2j * np.pi / L)) < TOL
            and abs(dist_01 - 4.0 / L) < TOL
            and abs(S_half - math.log(2.0)) < TOL
            and abs(corr - 1.0 / L) < TOL,
            f"2c W-state witness (L={L}): e^(iP)=-1, zeta_L=e^(2pi i/{L}), "
            f"||rho_01 - |00><00|||_1={dist_01:.4f}=4/L, S_half=ln(2), C(L/2)=1/{L}"
        )

    # --- 2d. Integer-filling SRE control: Spin-1 AKLT state (q_x = S_x^z + 1, nu = 1 in Z) ---
    # AKLT MPS matrices (bond dim 2, physical dim 3: m = +1, 0, -1 -> q = 2, 1, 0):
    A_plus = math.sqrt(2.0 / 3.0) * np.array([[0, 1], [0, 0]], dtype=complex)   # q = 2
    A_zero = -math.sqrt(1.0 / 3.0) * np.array([[1, 0], [0, -1]], dtype=complex)  # q = 1
    A_minus = -math.sqrt(2.0 / 3.0) * np.array([[0, 0], [1, 0]], dtype=complex)  # q = 0
    As = [A_plus, A_zero, A_minus]
    qs = [2, 1, 0]

    # Verify MPS transfer matrix E(theta) = sum_s e^{i theta q_s} A_s otimes conj(A_s)
    # and check the exact virtual U(1) symmetry A_s e^{i theta q_s} = e^{i theta} V(theta) A_s V(theta)^{-1}
    # with V(theta) = diag(e^{i theta / 2}, e^{-i theta / 2}) -> integer charge per cell kappa = 1!
    for theta in (0.37, 1.23, 2.71):
        V_virt = np.diag([np.exp(0.5j * theta), np.exp(-0.5j * theta)])
        for A_s, q_s in zip(As, qs):
            lhs = np.exp(1j * theta * q_s) * A_s
            rhs = np.exp(1j * theta * 1) * (V_virt @ A_s @ V_virt.conj().T)
            assert np.allclose(lhs, rhs, atol=TOL)
    check(True, "2d AKLT spin-1 MPS: exact virtual U(1) covariance yields integer bulk charge kappa = 1")

    # Compute exact thermodynamic-limit expectation psi_AKLT(exp(i (2pi / N) Q_{[0, N-1]}))
    # using the 4x4 transfer matrix E(theta):
    # Right fixed point is I_2 / sqrt(2), left fixed point is I_2 / sqrt(2) (since sum A_s A_s^dag = I_2).
    def transfer_matrix(theta: float) -> np.ndarray:
        E = np.zeros((4, 4), dtype=complex)
        for A_s, q_s in zip(As, qs):
            E += np.exp(1j * theta * q_s) * np.kron(A_s, A_s.conj())
        return E

    v_fp = np.eye(2, dtype=complex).reshape(4) / math.sqrt(2.0)
    E0 = transfer_matrix(0.0)
    check(np.allclose(E0 @ v_fp, v_fp, atol=TOL) and np.allclose(v_fp.conj() @ E0, v_fp.conj(), atol=TOL),
          "2d AKLT spin-1: transfer matrix normalized with leading eigenvalue 1")

    # Check convergence of psi_AKLT(e^{i (2pi/N) Q_{[0, N-1]}}) -> e^{2pi i * 1} = 1 as N grows
    vals = []
    for N in (4, 8, 16, 32, 64):
        EN = np.linalg.matrix_power(transfer_matrix(2.0 * np.pi / N), N)
        val = complex(v_fp.conj() @ EN @ v_fp)
        vals.append((N, val))
    check(abs(vals[-1][1] - 1.0) < 1e-2 and abs(vals[-1][1] - 1.0) < abs(vals[0][1] - 1.0) / 10.0,
          f"2d AKLT spin-1: psi(exp(2pi i Q_[0,N-1]/N)) converges to 1 (N=4: {vals[0][1].real:.4f}, N=64: {vals[-1][1].real:.6f})")

    # Also build exact finite-ring AKLT statevector on L = 4, 6 and verify e^{iP_L} = 1, zeta_L = 1, psi^W(T_L) = 1
    for L in (4, 6):
        dim = 3 ** L
        psi_aklt = np.zeros(dim, dtype=complex)
        for idx in range(dim):
            digits = []
            tmp = idx
            for _ in range(L):
                digits.append(tmp % 3)
                tmp //= 3
            digits.reverse()
            M = np.eye(2, dtype=complex)
            for s in digits:
                M = M @ As[s]
            psi_aklt[idx] = np.trace(M)
        psi_aklt /= np.linalg.norm(psi_aklt)
        chi_P = complex(np.vdot(psi_aklt, ring_translation_apply(psi_aklt, L, d=3, shift=1)))
        # Compute total charge and twisted momentum
        q_diag = np.zeros(dim, dtype=int)
        ramp_diag = np.zeros(dim, dtype=float)
        for idx in range(dim):
            tmp = idx
            for pos in range(L - 1, -1, -1):
                s = tmp % 3
                tmp //= 3
                q_diag[idx] += qs[s]
                ramp_diag[idx] += (2.0 * np.pi * pos / L) * qs[s]
        zeta_L = complex(np.sum(np.abs(psi_aklt) ** 2 * np.exp(1j * 2.0 * np.pi * q_diag / L)))
        psi_tw = np.exp(1j * ramp_diag) * psi_aklt
        chi_P_tw = complex(np.vdot(psi_tw, ring_translation_apply(psi_tw, L, d=3, shift=1)))
        check(abs(chi_P - 1.0) < TOL and abs(zeta_L - 1.0) < TOL and abs(chi_P_tw - 1.0) < TOL,
              f"2d AKLT finite ring (L={L}, nu=1): e^(iP)={chi_P.real:+.6f}, zeta_L={zeta_L.real:+.6f}, psi^W(T)={chi_P_tw.real:+.6f}")


# =============================================================================
# SUITE 3: Nonzero Momentum, FDLU Causal Split, Sharpness, Lemmas U3/U4 & Z_n
# =============================================================================

def run_suite_3() -> None:
    print("\n=== SUITE 3: Nonzero Momentum, FDLU Causal Cut-and-Glue, UAL Lemmas & Z_n LSM ===")

    # --- 3a. Exact FDLU causal split Z_L = Z_{L,cut} Z_{L,bulk} & exact Schmidt factorization ---
    # Test a nontrivial depth-2 FDLU (1D cluster state circuit U_L = prod_x CZ_{x, x+1} * H^{\otimes L},
    # plus a non-translation-invariant on-site phase-and-entangler perturbation that still yields a
    # translation eigenstate! Even better: test BOTH the translation-invariant cluster circuit AND a
    # non-translation-invariant FDLU that prepares the EXACT same cluster state via site-dependent
    # local unitaries on |0...0>!).
    L = 8  # L = 8 * xi with xi = 1 for depth-1 CZ layer (actually CZs commute so lightcone radius xi = 1!)
    H_gate = np.array([[1, 1], [1, -1]], dtype=complex) / math.sqrt(2.0)
    # Layer 1 (on-site): H on all sites; Layer 2 (even bonds): CZ_{0,1}, CZ_{2,3}, CZ_{4,5}, CZ_{6,7};
    # Layer 3 (odd bonds): CZ_{1,2}, CZ_{3,4}, CZ_{5,6}, CZ_{7,0}.
    # Wait: even + odd CZ layers commute, so total lightcone radius is xi = 1 (effective depth 1 for support spread)!
    # Let's add site-dependent diagonal Z-rotations BEFORE H? No, Z|0> = |0>, so add site-dependent
    # phases on |0> and |1> BEFORE CZ? No, add arbitrary site-dependent phases on |0> (trivial) or
    # use a 2-layer brickwork circuit with non-identical gates whose product still produces a T-invariant state!
    # Wait: even simpler, take ANY translation-invariant depth-1 commuting circuit U_L = prod_x u_{x, x+1}
    # (like CZ_{x, x+1} * exp(i phi Z_x Z_{x+1})) with an additional site-dependent phase gate on |0>
    # that makes U_L non-translation-invariant!
    rng = np.random.default_rng(2025)
    U_H = kron_list([H_gate] * L)
    # Site-dependent gate R_x acting trivially on |0> (i.e. R_x = diag(1, e^{i theta_x})) before H:
    # Then R_x |0> = |0>, so U_L = U_CZ * U_H * R still prepares the EXACT cluster state!
    thetas = rng.uniform(0, 2 * np.pi, size=L)
    R_non_ti = kron_list([np.diag([1.0, np.exp(1j * th)]) for th in thetas])

    # Build U_L = L_odd @ L_even @ U_H @ R_non_ti
    L_even = np.eye(2 ** L, dtype=complex)
    L_odd = np.eye(2 ** L, dtype=complex)
    for x in range(0, L, 2):
        L_even = L_even @ embed_two_site(CZ, x, x + 1, L)
    for x in range(1, L, 2):
        L_odd = L_odd @ embed_two_site(CZ, x, (x + 1) % L, L)
    U_L = L_odd @ L_even @ U_H @ R_non_ti
    psi_0 = np.zeros(2 ** L, dtype=complex)
    psi_0[0] = 1.0
    psi_cluster = U_L @ psi_0

    T_L = ring_translation_matrix(L, d=2)
    # Check U_L is NOT translation-invariant, yet psi_cluster IS a T_L eigenstate with e^{iP} = 1!
    comm_norm = np.linalg.norm(T_L @ U_L @ T_L.conj().T - U_L)
    chi_P = complex(np.vdot(psi_cluster, T_L @ psi_cluster))
    check(comm_norm > 1.0 and abs(chi_P - 1.0) < TOL,
          f"3a non-TI FDLU preparing TI cluster state (L={L}): ||T U T^dag - U||={comm_norm:.2f}, e^(iP)={chi_P.real:+.6f}")

    # Explicitly perform causal split of Z_L = T_L U_L^dag T_L^dag U_L at cut (-1, 0):
    # Note: for U_L = (prod CZ) @ U_H @ R, T_L U_L^dag T_L^dag U_L = (T R^dag T^dag) (T U_H^dag T^dag) (T prod CZ T^dag) (prod CZ) U_H R
    # The CZs cancel identically (since prod CZ is TI!), leaving (T R^dag T^dag) R (on-site!), which trivially splits!
    # Let's do a GENUINELY NON-COMMUTING 2-layer brickwork circuit U_L = (prod_{odd} g_2) (prod_{even} g_1)
    # where g_1, g_2 are generic 2-qubit gates, and check Z_L = Z_{L,cut} Z_{L,bulk} on L=10 (xi = 2? No: for 1 layer
    # of even bonds followed by 1 layer of odd bonds, lightcone radius of U_L is xi = 2, wait: for 2 layers with R=1,
    # lightcone radius is xi = 2! Let's check exact causal split on L = 8 with depth-1 commuting + generic 1-site,
    # AND on L = 10 for Z_L = T_L U_L^dag T_L^dag U_L with depth-1 nearest-neighbor gates!).
    # Wait: for a depth-1 nearest-neighbor circuit U_L = prod_{x even} u_{x, x+1} (R=1, D=1, xi=1):
    # To get a T_L-invariant state from depth-1, notice |psi> = (|singlet>)_{01} (|singlet>)_{23}... is only T^2-invariant.
    # Let's construct a genuine non-commuting translation-invariant 1-layer local circuit? No, a depth-1 brickwork
    # circuit is NOT T_1-invariant unless gates commute or are product gates!
    # For a commuting depth-1 circuit U_L = prod_{x=0}^{L-1} u_{x, x+1} where u_{x, x+1} = exp(i alpha Z_x Z_{x+1}):
    # Add a nontrivial non-commuting on-site layer V_1 BEFORE and V_2 AFTER, OR add site-dependent local gates
    # u_x on |0> so Z_L is genuinely nontrivial (range 2) on L = 8!
    alpha = 0.73
    ZZ2 = np.kron(SZ, SZ)
    u_zz = expm(1j * alpha * ZZ2)
    # Make U_L = (prod_x u_zz(x, x+1)) @ U_H @ R_non_ti:
    # Actually let's use a 1-site basis change W_site on all sites so T_L U_L^dag T_L^dag doesn't trivially cancel!
    # Wait: if U_L = W_TI @ R_non_ti, then T U^dag T^dag U = (T R^dag T^dag) R (always on-site).
    # What if U_L = U_TI @ V_stab where V_stab is a 2-qubit brickwork circuit that STABILIZES |0...0> (up to phase)
    # ONLY on the |0...0> sector (e.g., controlled-U acting nontrivially on {|01>, |10>, |11>} and as I on |00>)?!
    # GENIUS!! Build a generic non-TI 2-qubit gate v_x acting as 1 on |00> and a random 3x3 unitary on {|01>,|10>,|11>}!
    # Then V_stab = prod_{even x} v_{x, x+1} satisfies V_stab |0...0> = |0...0>, so U_L = U_TI @ V_stab
    # prepares the EXACT TI state U_TI |0...0>, while Z_L = T_L U_L^dag T_L^dag U_L = (T V_stab^dag T^dag) V_stab
    # is a GENUINE NON-COMMUTING DEPTH-2 BRICKWORK CIRCUIT of lightcone radius 2 on L = 8!!
    def rand_stabilizing_2q(rng_obj) -> np.ndarray:
        M = rng_obj.normal(size=(3, 3)) + 1j * rng_obj.normal(size=(3, 3))
        Q, Rmat = np.linalg.qr(M)
        Q = Q @ np.diag(np.diag(Rmat) / np.abs(np.diag(Rmat)))
        G = np.eye(4, dtype=complex)
        G[1:, 1:] = Q
        return G

    L_split = 8
    gates_V = [rand_stabilizing_2q(rng) for _ in range(L_split // 2)]
    V_stab = np.eye(2 ** L_split, dtype=complex)
    for k, g2 in enumerate(gates_V):
        V_stab = V_stab @ embed_two_site(g2, 2 * k, 2 * k + 1, L_split)
    # Notice T_L V_stab^dag T_L^dag acts on odd bonds (1,2), (3,4), (5,6), (7,0)!
    # Layer 1 of Z_L = V_stab (even bonds: (0,1), (2,3), (4,5), (6,7)) -> NO gate crosses (-1, 0) = (7, 0)!
    # Layer 2 of Z_L = T_L V_stab^dag T_L^dag (odd bonds: (1,2), (3,4), (5,6), (7,0)) -> ONLY gate on (7, 0) crosses (-1, 0)!
    #Wait: let's put the crossing gate in Layer 1 by shifting V_stab by 1 site!
    # Layer 1 = T V_stab T^dag (odd bonds, (7,0) crosses cut!), Layer 2 = V_stab^dag (even bonds: (0,1) and (6,7) touch {7,0}!)
    G1_cut = embed_two_site(gates_V[-1], L_split - 1, 0, L_split)
    G1_bulk = np.eye(2 ** L_split, dtype=complex)
    for k in range(L_split // 2 - 1):
        G1_bulk = G1_bulk @ embed_two_site(gates_V[k], 2 * k + 1, 2 * k + 2, L_split)
    # Layer 2 gates intersecting S_1 = {7, 0} are (0, 1) and (6, 7)!
    G2_cut = embed_two_site(gates_V[0].conj().T, 0, 1, L_split) @ embed_two_site(gates_V[-1].conj().T, 6, 7, L_split)
    G2_bulk = embed_two_site(gates_V[1].conj().T, 2, 3, L_split) @ embed_two_site(gates_V[2].conj().T, 4, 5, L_split)

    Z_L = (V_stab.conj().T) @ (T_L @ V_stab @ T_L.conj().T)
    Z_cut = G2_cut @ G1_cut    # supported strictly on J_0 = {6, 7, 0, 1}
    Z_bulk = G2_bulk @ G1_bulk  # supported strictly on open chain [0, 7] with NO gate crossing (7, 0)
    check(np.allclose(Z_L, Z_cut @ Z_bulk, atol=TOL),
          "3a causal split: exact identity Z_L = Z_{L,cut} Z_{L,bulk} for non-commuting brickwork circuit (L=8)")

    # Verify exact factorization of Z_bulk |0...0> on J_0 = A_L u A_R ({6,7} u {0,1}):
    psi_0_8 = np.zeros(2 ** L_split, dtype=complex)
    psi_0_8[0] = 1.0
    vec_bulk = Z_bulk @ psi_0_8
    rho_J0 = reduced_density_matrix(vec_bulk, [6, 7, 0, 1], L_split)
    rho_AL = reduced_density_matrix(vec_bulk, [6, 7], L_split)
    rho_AR = reduced_density_matrix(vec_bulk, [0, 1], L_split)
    check(np.allclose(rho_J0, np.kron(rho_AL, rho_AR), atol=TOL),
          "3a causal split: exact Schmidt factorization rho_{J0} = rho_{A_L} otimes rho_{A_R}")

    # --- 3b. Exact L = 2 sharpness witness (L < 8*xi allows e^{iP_2} = -1) ---
    # Single 2-qubit gate U_singlet (depth 1, range R=1, xi=1) maps |00> -> (|01> - |10>)/sqrt(2)
    U_singlet = np.array([
        [0, 1, 0, 0],
        [1 / math.sqrt(2), 0, 1 / math.sqrt(2), 0],
        [-1 / math.sqrt(2), 0, 1 / math.sqrt(2), 0],
        [0, 0, 0, 1],
    ], dtype=complex)
    assert np.allclose(U_singlet.conj().T @ U_singlet, np.eye(4), atol=TOL)
    psi_singlet = U_singlet @ np.array([1, 0, 0, 0], dtype=complex)
    T_2 = ring_translation_matrix(2, d=2)
    chi_P2 = complex(np.vdot(psi_singlet, T_2 @ psi_singlet))
    check(abs(chi_P2 - (-1.0)) < TOL,
          f"3b L=2 sharpness witness: single 2-qubit gate (xi=1) prepares singlet with e^(iP_2) = {chi_P2.real:+.6f}")

    # --- 3c. Elementary Pure-State Schmidt Stability Lemma U4 (1000 random tests) ---
    rng = np.random.default_rng(999)
    max_ratio = 0.0
    for trial in range(1000):
        dA = int(rng.integers(2, 7))
        dB = int(rng.integers(2, 7))
        a = rng.normal(size=dA) + 1j * rng.normal(size=dA)
        a /= np.linalg.norm(a)
        b = rng.normal(size=dB) + 1j * rng.normal(size=dB)
        b /= np.linalg.norm(b)
        prod = np.kron(a, b)
        noise = rng.normal(size=dA * dB) + 1j * rng.normal(size=dA * dB)
        noise /= np.linalg.norm(noise)
        eps = float(10.0 ** rng.uniform(-5, -0.5))
        chi = prod + eps * noise
        chi /= np.linalg.norm(chi)
        # Random nearby product density matrix sigma_A otimes sigma_B
        sA = np.outer(a, a.conj())
        sB = np.outer(b, b.conj())
        delta = trace_norm(np.outer(chi, chi.conj()) - np.kron(sA, sB))
        # Compute top Schmidt vector of chi
        u, svals, vh = svd(chi.reshape(dA, dB), full_matrices=False)
        top_prod = np.kron(u[:, 0], vh[0, :])
        # Optimal global phase
        phase = np.vdot(top_prod, chi)
        phase = phase / abs(phase) if abs(phase) > 0 else 1.0
        dist_vec = float(np.linalg.norm(chi - phase * top_prod))
        bound = math.sqrt(3.0 * delta)
        assert dist_vec <= bound + 1e-12, f"Lemma U4 violated: {dist_vec} > {bound}"
        if delta > 1e-12:
            max_ratio = max(max_ratio, dist_vec / bound)
    check(True, f"3c Lemma U4 (Schmidt stability): 1000/1000 random tests satisfy ||chi - a x b|| <= sqrt(3 delta) (max ratio={max_ratio:.4f})")

    # --- 3c (part 2). UAL Interaction-Picture Boundary Factorization Lemma U3 & Polar Approximation Lemma U2 ---
    # Construct a finite-ring UAL Hamiltonian H_L = sum_{x, y} amp(d_ring) h_{x, y} with exponential decay
    # on L = 10, factorize U_L = W_cut U_{L,bulk} across cut (-1, 0), and verify monotonic exponential
    # localization of W_cut around (-1, 0) AND the Lemma U2 polar local unitary bound ||U~ - W_cut|| <= 3 delta.
    L_ual = 10
    dim_ual = 2 ** L_ual
    H_full = np.zeros((dim_ual, dim_ual), dtype=complex)
    H_bulk = np.zeros((dim_ual, dim_ual), dtype=complex)
    for x in range(L_ual):
        for y in range(x + 1, L_ual):
            d_lin = y - x
            d_ring = min(d_lin, L_ual - d_lin)
            if d_ring > L_ual // 2 - 1:
                continue  # strict geodesic arcs (diameter <= 4)
            amp = 0.20 * math.exp(-1.5 * (d_ring - 1))
            term = amp * embed_two_site(np.kron(SX, SX) + 0.7 * np.kron(SZ, SZ), x, y, L_ual)
            H_full += term
            crosses_cut = (d_lin > L_ual - d_lin)
            if not crosses_cut:
                H_bulk += term
    U_full = expm(-1j * H_full)
    U_bulk = expm(-1j * H_bulk)
    W_cut = U_full @ U_bulk.conj().T
    errs = []
    polar_ok = True
    polar_ratio = 0.0
    for rad in (1, 2, 3, 4):
        keep = sorted({(-k) % L_ual for k in range(1, rad + 1)} | {k % L_ual for k in range(rad)})
        A_loc = partial_trace_operator(W_cut, keep, L_ual, d=2)
        delta = float(np.linalg.norm(W_cut - A_loc, ord=2))
        errs.append((rad, delta))
        if delta <= 1.0 / 6.0:
            # Polar unitary U_tilde = A (A^dag A)^{-1/2} supported strictly on keep
            evals_m, evecs_m = np.linalg.eigh(A_loc.conj().T @ A_loc)
            inv_sqrt = (evecs_m * (evals_m ** -0.5)) @ evecs_m.conj().T
            U_tilde = A_loc @ inv_sqrt
            assert np.allclose(U_tilde.conj().T @ U_tilde, np.eye(dim_ual), atol=TOL)
            u_err = float(np.linalg.norm(U_tilde - W_cut, ord=2))
            if u_err > 3.0 * delta + 1e-12:
                polar_ok = False
            polar_ratio = max(polar_ratio, u_err / delta)
    check(
        errs[0][1] > errs[1][1] > errs[2][1] > errs[3][1] and errs[3][1] < 5e-3,
        f"3c Lemma U3 (UAL boundary factorization, L=10): W_cut tail decays monotonically "
        f"(r=1: {errs[0][1]:.3e}, r=2: {errs[1][1]:.3e}, r=3: {errs[2][1]:.3e}, r=4: {errs[3][1]:.3e})"
    )
    check(
        polar_ok,
        f"3c Lemma U2 (polar local unitary approximation): ||U~ - W_cut|| <= 3 delta verified (max ratio={polar_ratio:.4f})"
    )

    # --- 3d. Bonus Corollary: Discrete Z_n x Z_L LSM twist identity (n = 2, 3) ---
    for n, L_zn in [(2, 6), (3, 6)]:
        d_zn = n
        z0 = np.diag([np.exp(2j * np.pi * k / n) for k in range(n)])
        T_zn = ring_translation_matrix(L_zn, d=d_zn)
        Z_tot = kron_list([z0] * L_zn)
        W_zn = kron_list([np.linalg.matrix_power(z0, x) for x in range(L_zn)])
        # Check T_zn W_zn T_zn^{-1} = Z_tot^{-1} W_zn
        # (since T z_x^x T^{-1} = z_{x+1}^x = z_{x+1}^{x+1} z_{x+1}^{-1}, and at x=L-1: z_0^{L-1} = z_0^{-1} as n|L!)
        lhs = T_zn @ W_zn @ T_zn.conj().T
        rhs = Z_tot.conj().T @ W_zn
        check(np.allclose(lhs, rhs, atol=TOL),
              f"3d Z_{n} x Z_{L_zn} twist: exact identity T W T^dag = Z^dag W (boosts momentum by e^(-2pi i q/{n}))")

    # --- 3e. Proposition 1.3: Explicit S_FDLU != S_UAL witness |psi_L^ZZ> = exp(-i H_L) |+>^{x L} ---
    # Check exact analytical X_0 and X_0 X_r formulas against full 2^L statevector evolution and verify strictly positive
    # connected correlator at all distances 1 <= r <= L//2 (implying |psi_L^ZZ> cannot lie in S_FDLU(xi) once L >= 4 xi + 4).
    for L_zz in (6, 8, 10):
        dim_zz = 2 ** L_zz
        ket_plus = np.ones(dim_zz, dtype=complex) / math.sqrt(dim_zz)
        H_zz = np.zeros((dim_zz, dim_zz), dtype=complex)
        J_mat = np.zeros((L_zz, L_zz))
        for x in range(L_zz):
            for y in range(x + 1, L_zz):
                d_ring = min(y - x, L_zz - (y - x))
                J_xy = 0.25 * math.exp(-d_ring)
                J_mat[x, y] = J_mat[y, x] = J_xy
                H_zz += J_xy * embed_two_site(np.kron(SZ, SZ), x, y, L_zz)
        # H_zz is strictly diagonal in computational basis, so exp(-i H_zz) is exact elementwise
        psi_zz = np.exp(-1j * np.diag(H_zz)) * ket_plus
        X0 = kron_list([SX] + [np.eye(2, dtype=complex)] * (L_zz - 1))
        exp_X0 = float(np.real(np.vdot(psi_zz, X0 @ psi_zz)))
        analytic_X0 = math.prod(math.cos(2.0 * J_mat[0, y]) for y in range(1, L_zz))
        max_diff = abs(exp_X0 - analytic_X0)
        min_conn = float("inf")
        min_lb = float("inf")
        for r in range(1, L_zz // 2 + 1):
            ops_r = [np.eye(2, dtype=complex)] * L_zz
            ops_r[0] = SX
            ops_r[r] = SX
            Xr0 = kron_list(ops_r)
            exp_X0Xr = float(np.real(np.vdot(psi_zz, Xr0 @ psi_zz)))
            conn_num = exp_X0Xr - exp_X0 * exp_X0
            prod_plus = math.prod(math.cos(2.0 * (J_mat[0, y] + J_mat[r, y])) for y in range(L_zz) if y not in (0, r))
            prod_minus = math.prod(math.cos(2.0 * (J_mat[0, y] - J_mat[r, y])) for y in range(L_zz) if y not in (0, r))
            prod_single = math.prod(math.cos(2.0 * J_mat[0, y]) * math.cos(2.0 * J_mat[r, y]) for y in range(L_zz) if y not in (0, r))
            conn_exact = 0.5 * (prod_plus + prod_minus) - (math.cos(2.0 * J_mat[0, r]) ** 2) * prod_single
            conn_lb = (math.sin(2.0 * J_mat[0, r]) ** 2) * prod_single
            max_diff = max(max_diff, abs(conn_num - conn_exact))
            min_conn = min(min_conn, conn_num)
            min_lb = min(min_lb, conn_num - conn_lb)
        check(
            max_diff < 1e-13 and min_conn > 0.0 and min_lb >= -1e-14,
            f"3e Prop 1.3 (S_FDLU != S_UAL witness |psi_L^ZZ>, L={L_zz}): exact connected X_0 X_r match "
            f"(max err={max_diff:.2e}, min <X_0 X_r>_c={min_conn:.3e} >= sin^2 lower bound)"
        )


def main() -> int:
    print("==========================================================================")
    print("PC-005660 Unified Operator-Algebraic LSM Framework — Verification Suite")
    print("==========================================================================")
    run_suite_1()
    run_suite_2()
    run_suite_3()
    print("\nALL VERIFICATION CHECKS PASSED SUCCESSFULLY.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
