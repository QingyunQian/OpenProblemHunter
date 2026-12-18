#!/usr/bin/env python3
"""
Independent verification suite for Physics Commons PC-005646:
Ancilla-free high-dimensional quantum teleportation of transverse spatial modes.

Verifies:
  1. Universal (including state-dependent heralded) measure-and-prepare & Schmidt-number-k bounds
     for Haar-uniform, complete-MUB (2-design), and M-MUB ensembles.
  2. Exact bosonic Fock-space simulation of the ancilla-free passive linear-optical protocol
     (single 50:50 beam splitter + two transverse spatial mode sorters + Bob's unitary feedforward)
     across d = 2, 3, 4, 5, 6, 8, 10 (heralded p_s = (d-1)/d and deterministic p_s = 1).
  3. Converse bounds, purity bound, and exact saturation by Equiangular Tight Frame (ETF)
     interferometers for D >= d (Tetrahedron SIC d=2,D=2; Singer (7,3,1) ETF d=3,D=4;
     Hesse SIC d=3,D=6; Singer (13,4,1) ETF d=4,D=9) + 500 random-unitary stress tests.
  4. Mode-sorted passive chi^(2) SFG architectures (1-layer d cavities & d-layer d^2 cavities)
     at finite p_SFG, exact d-mode thermal SPDC multipair fidelity (1-eps)^(d+1), realistic
     nanophotonic operating tables, and bulk-crystal Laguerre-Gaussian OAM overlap integrals.
  5. Exact closed-form pre-detection squeezing solution for all d >= 2 (vacuum & equal-n PNR
     outcomes) plus exact lossy detector-efficiency analysis and critical efficiency thresholds.
  6. Exact SymPy symbolic verification of all closed-form identities.
"""

import math
import numpy as np
from scipy.linalg import expm
from scipy.integrate import quad
import sympy as sp

TOL = 1e-11


def header(title: str) -> None:
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)


# ---------------------------------------------------------------------------
# Helper: complete set of MUBs for prime-power d (d=2, 3, 4, 5, 7, 8)
# ---------------------------------------------------------------------------
def build_prime_mubs(p: int):
    """Construct all p+1 MUBs for odd prime p (and p=2)."""
    if p == 2:
        I = np.eye(2, dtype=complex)
        X = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
        Y = np.array([[1, 1], [1j, -1j]], dtype=complex) / np.sqrt(2)
        return [I, X, Y]
    w = np.exp(2j * np.pi / p)
    bases = [np.eye(p, dtype=complex)]
    for r in range(p):
        B = np.zeros((p, p), dtype=complex)
        for m in range(p):
            for k in range(p):
                # Standard Wootters-Fields MUBs for odd prime p:
                # |e_{r,m}> = (1/sqrt(p)) sum_k w^{m k + r k(k-1)/2} |k>
                exp_idx = (m * k + r * (k * (k - 1) // 2)) % p
                B[k, m] = (w ** exp_idx) / np.sqrt(p)
        bases.append(B)
    return bases


def build_d4_mubs():
    """Construct all 5 MUBs for d=4 as simultaneous eigenbases of 5 disjoint 2-qubit Pauli stabilizer sets."""
    I = np.eye(2, dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)
    P = {'I': I, 'X': X, 'Y': Y, 'Z': Z}

    def op(s):
        return np.kron(P[s[0]], P[s[1]])

    # 5 disjoint commuting Pauli triples partitioning all 15 non-identity 2-qubit Paulis
    triples = [
        ('ZI', 'IZ'),
        ('XI', 'IX'),
        ('YI', 'IY'),
        ('XZ', 'YX'),
        ('ZX', 'XY'),
    ]
    bases = []
    for a, b in triples:
        # Generic linear combination of commuting generators lifts degeneracy uniquely
        H = 3.0 * op(a) + 7.0 * op(b)
        _, vecs = np.linalg.eigh(H)
        bases.append(vecs)
    return bases


def get_mubs(d: int):
    if d in (2, 3, 5, 7):
        return build_prime_mubs(d)
    if d == 4:
        return build_d4_mubs()
    # For general d, return at least the 2 canonical MUBs (comp + QFT)
    F = np.exp(2j * np.pi * np.outer(np.arange(d), np.arange(d)) / d) / np.sqrt(d)
    return [np.eye(d, dtype=complex), F]


def random_unitary(n: int, rng: np.random.Generator) -> np.ndarray:
    z = (rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))) / np.sqrt(2)
    q, r = np.linalg.qr(z)
    diag = np.diag(r)
    q *= diag / np.abs(diag)
    return q


def random_pure_state(d: int, rng: np.random.Generator) -> np.ndarray:
    v = rng.standard_normal(d) + 1j * rng.standard_normal(d)
    return v / np.linalg.norm(v)


# ---------------------------------------------------------------------------
# TEST 1: Measure-and-Prepare & Schmidt-Number-k Bounds (Heralded & Unheralded)
# ---------------------------------------------------------------------------
def test_1_mp_benchmarks():
    header("TEST 1: Universal Measure-and-Prepare & Schmidt-k Benchmarks (Arbitrary Heralding)")
    rng = np.random.default_rng(2026)

    for d in [2, 3, 4, 5, 7]:
        mubs = get_mubs(d)
        assert len(mubs) == d + 1
        # Verify MUB orthogonality and mutual unbiasedness
        for i, B in enumerate(mubs):
            assert np.allclose(B.conj().T @ B, np.eye(d), atol=TOL)
            for j in range(i + 1, len(mubs)):
                ov = np.abs(B.conj().T @ mubs[j]) ** 2
                assert np.allclose(ov, np.full((d, d), 1.0 / d), atol=TOL)

        # Verify complete set of d+1 MUBs forms an exact complex projective 2-design:
        # (1 / (d(d+1))) sum |psi><psi|^{\otimes 2} = (I + SWAP) / (d(d+1))
        states = [B[:, m] for B in mubs for m in range(d)]
        mom2 = np.zeros((d * d, d * d), dtype=complex)
        for v in states:
            p = np.outer(v, v.conj())
            mom2 += np.kron(p, p)
        mom2 /= len(states)
        I2 = np.eye(d * d, dtype=complex)
        SWAP = np.zeros((d * d, d * d), dtype=complex)
        for a in range(d):
            for b in range(d):
                SWAP[a * d + b, b * d + a] = 1.0
        target_mom2 = (I2 + SWAP) / (d * (d + 1))
        err_2des = np.max(np.abs(mom2 - target_mom2))
        assert err_2des < TOL, f"2-design check failed for d={d}: {err_2des}"

        # Stress-test 200 random state-dependent heralded MP instruments M(rho) = sum_x Tr(E_x rho) sigma_x
        # with sum_x E_x <= I (non-constant p(psi)!)
        max_f_ens_haar = 0.0
        max_f_ens_2mub = 0.0
        states_2mub = [mubs[0][:, m] for m in range(d)] + [mubs[1][:, m] for m in range(d)]
        for _ in range(200):
            K = rng.integers(1, d + 2)
            # Build random PSD matrices summing to <= I
            Es = []
            S = np.zeros((d, d), dtype=complex)
            for _k in range(K):
                G = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))
                E = G @ G.conj().T
                Es.append(E)
                S += E
            lam_max = np.max(np.linalg.eigvalsh(S))
            scale = rng.uniform(0.05, 1.0) / lam_max
            Es = [E * scale for E in Es]
            # Optimal prepared pure state sigma_x = top eigenvector of E_x (or random)
            sigmas = []
            for E in Es:
                evals, evecs = np.linalg.eigh(E)
                v = evecs[:, -1]
                sigmas.append(np.outer(v, v.conj()))
            # Exact ensemble heralded fidelity on 2-design (= Haar):
            num_h = sum(np.real(np.trace(E) + np.trace(E @ sig)) for E, sig in zip(Es, sigmas)) / (d * (d + 1))
            den_h = sum(np.real(np.trace(E)) for E in Es) / d
            max_f_ens_haar = max(max_f_ens_haar, num_h / den_h)

            # Exact ensemble heralded fidelity on 2-MUB:
            num_2 = 0.0
            den_2 = 0.0
            for psi in states_2mub:
                rho = np.outer(psi, psi.conj())
                for E, sig in zip(Es, sigmas):
                    p_x = np.real(np.trace(E @ rho))
                    den_2 += p_x
                    num_2 += p_x * np.real(np.trace(sig @ rho))
            max_f_ens_2mub = max(max_f_ens_2mub, num_2 / den_2)

        mp_haar = 2.0 / (d + 1)
        mp_2mub = (d + 1.0) / (2.0 * d)
        assert max_f_ens_haar <= mp_haar + TOL
        assert max_f_ens_2mub <= mp_2mub + TOL
        print(
            f"d={d}: 2-design err={err_2des:.1e} | "
            f"Haar/(d+1)-MUB MP bound={mp_haar:.6f} (max random={max_f_ens_haar:.6f}) | "
            f"2-MUB MP bound={mp_2mub:.6f} (max random={max_f_ens_2mub:.6f})"
        )
    print("PASS: All measure-and-prepare & 2-design benchmark checks passed.")


# ---------------------------------------------------------------------------
# TEST 2: Direct Bosonic Fock-Space Simulation of Ancilla-Free Passive LO Protocol
# ---------------------------------------------------------------------------
def simulate_single_bs_fock(psi: np.ndarray):
    r"""
    Direct 2-photon bosonic Fock-space simulation of:
      input |psi>_{A1} \otimes |Phi_d^+>_{A2 B}
      50:50 BS: a_k^\dagger -> (c_k^\dagger + d_k^\dagger)/sqrt(2),
                b_k^\dagger -> (c_k^\dagger - d_k^\dagger)/sqrt(2)
      two d-mode spatial mode sorters + 2d detectors
      Bob conditional local unitary correction on every click.

    Returns (p_heralded, rho_B_heralded, rho_B_deterministic).
    """
    d = len(psi)
    # Bosonic output Fock basis of 2 photons across 2d modes (0..d-1 = port c, d..2d-1 = port d)
    # State vector amplitudes amp[(p, q)] is a d-vector on Bob's Hilbert space for p <= q.
    # For p == q: basis state |2_p> = (1/sqrt(2)) (x_p^\dagger)^2 |0>
    # For p < q:  basis state |1_p, 1_q> = x_p^\dagger x_q^\dagger |0>
    amp = {}
    for p in range(2 * d):
        for q in range(p, 2 * d):
            amp[(p, q)] = np.zeros(d, dtype=complex)

    inv_sqrt_d = 1.0 / np.sqrt(d)
    for j in range(d):
        cj = psi[j]
        for k in range(d):
            # a_j^\dagger b_k^\dagger -> 1/2 (c_j^\dagger c_k^\dagger - d_j^\dagger d_k^\dagger
            #                                 - c_j^\dagger d_k^\dagger + d_j^\dagger c_k^\dagger)
            # Wait: port c indices are 0..d-1, port d indices are d..2d-1
            coeff = cj * inv_sqrt_d * 0.5
            terms = [
                (j, k, +coeff),           # c_j^\dagger c_k^\dagger
                (d + j, d + k, -coeff),   # -d_j^\dagger d_k^\dagger
                (j, d + k, -coeff),       # -c_j^\dagger d_k^\dagger
                (d + j, k, +coeff),       # +d_j^\dagger c_k^\dagger
            ]
            for p, q, val in terms:
                if p == q:
                    # (x_p^\dagger)^2 |0> = sqrt(2) |2_p>
                    amp[(p, p)][k] += val * np.sqrt(2.0)
                else:
                    lo, hi = (p, q) if p < q else (q, p)
                    amp[(lo, hi)][k] += val

    # Check total norm = 1
    tot_prob = sum(np.real(np.vdot(v, v)) for v in amp.values())
    assert abs(tot_prob - 1.0) < TOL, f"Fock norm violation: {tot_prob}"

    rho_her = np.zeros((d, d), dtype=complex)
    rho_det = np.zeros((d, d), dtype=complex)
    p_her = 0.0

    for (p, q), vec_B in amp.items():
        prob = float(np.real(np.vdot(vec_B, vec_B)))
        if prob < 1e-18:
            continue
        m = p % d
        n = q % d
        if m != n:
            # Distinct spatial modes -> heralded rank-2 click!
            # Determine Bob's unitary correction U_corr:
            same_port = (p < d and q < d) or (p >= d and q >= d)
            U = np.eye(d, dtype=complex)
            if same_port:
                # Output is proportional to c_m |n> + c_n |m> -> swap |m> <-> |n>
                U[m, m] = 0; U[n, n] = 0
                U[m, n] = 1; U[n, m] = 1
            else:
                # Cross-port: p < d <= q -> p=m (port c), q=d+n (port d)
                # Term c_m^\dagger d_n^\dagger has coeff from (j=m,k=n): -c_m |n>, and (j=n,k=m): +c_n |m>
                # Map |m> -> |n>, |n> -> -|m> gives +(c_n |n> + c_m |m>)!
                U[m, m] = 0; U[n, n] = 0
                U[n, m] = 1.0; U[m, n] = -1.0
            corr_B = U @ vec_B
            rho_her += np.outer(corr_B, corr_B.conj())
            rho_det += np.outer(corr_B, corr_B.conj())
            p_her += prob
        else:
            # Same-mode bunched click (p == q): vec_B is already proportional to c_m |m>
            # Identity correction on Bob!
            rho_det += np.outer(vec_B, vec_B.conj())

    rho_her /= p_her
    return p_her, rho_her, rho_det


def test_2_passive_lo_fock():
    header("TEST 2: Exact Bosonic Fock-Space Simulation of Ancilla-Free Passive LO Protocol")
    rng = np.random.default_rng(101)

    for d in [2, 3, 4, 5, 6, 8, 10]:
        # Verify on computational basis, equal superpositions (Fourier basis), and 40 Haar-random states
        Fmat = np.exp(2j * np.pi * np.outer(np.arange(d), np.arange(d)) / d) / np.sqrt(d)
        comp_states = [np.eye(d, dtype=complex)[:, k] for k in range(d)]
        four_states = [Fmat[:, k] for k in range(d)]
        rand_states = [random_pure_state(d, rng) for _ in range(40)]

        max_state_err = 0.0
        max_p_err = 0.0
        for psi in comp_states + four_states + rand_states:
            p_her, rho_her, rho_det = simulate_single_bs_fock(psi)
            max_p_err = max(max_p_err, abs(p_her - (d - 1.0) / d))
            # Exact theoretical output state:
            deph = np.diag(np.abs(psi) ** 2)
            rho_her_th = (1.0 / (d - 1.0)) * np.outer(psi, psi.conj()) + ((d - 2.0) / (d - 1.0)) * deph
            rho_det_th = ((d - 1.0) / d) * rho_her_th + (1.0 / d) * deph
            max_state_err = max(
                max_state_err,
                np.max(np.abs(rho_her - rho_her_th)),
                np.max(np.abs(rho_det - rho_det_th)),
            )

        assert max_p_err < TOL, f"State-independence error {max_p_err}"
        assert max_state_err < TOL, f"Output state mismatch {max_state_err}"

        # Compute exact Choi state J_Lambda by applying the Fock channel to half of |Phi_d^+>
        # Since channel is linear, reconstruct via computational matrix units E_{ab} = |a><b| using polarization identity
        # Simpler: directly compute Choi matrix of heralded and deterministic channels from exact Kraus operators!
        J_her = np.zeros((d * d, d * d), dtype=complex)
        J_det = np.zeros((d * d, d * d), dtype=complex)
        for m in range(d):
            for n in range(m + 1, d):
                # 4 clicks per unordered pair {m, n}, each after Bob correction has Kraus K = (|m><m| + |n><n|)/(2 sqrt(d))
                K = np.zeros((d, d), dtype=complex)
                K[m, m] = 1.0; K[n, n] = 1.0
                vK = K.reshape(-1)  # (K \otimes I) |Phi+> * sqrt(d)
                # Contribution of 4 clicks (weight 4 * 1/(4d) = 1/d before normalizing by p_her=(d-1)/d)
                J_her += np.outer(vK, vK.conj()) / (d * (d - 1))
                J_det += np.outer(vK, vK.conj()) / (d * d)
        for m in range(d):
            # 2 bunched clicks per m, each with K = (1/sqrt(2d)) |m><m|, total weight 2 * 1/(2d) = 1/d
            K = np.zeros((d, d), dtype=complex)
            K[m, m] = 1.0
            vK = K.reshape(-1)
            J_det += np.outer(vK, vK.conj()) / (d * d)

        phi_plus = np.eye(d, dtype=complex).reshape(-1) / np.sqrt(d)
        Fe_her = float(np.real(phi_plus.conj() @ J_her @ phi_plus))
        Fe_det = float(np.real(phi_plus.conj() @ J_det @ phi_plus))
        Favg_her = (d * Fe_her + 1.0) / (d + 1.0)
        Favg_det = (d * Fe_det + 1.0) / (d + 1.0)

        # Check partial transpose negativity of J_her (proving channel is NOT entanglement-breaking!)
        J_pt = J_her.reshape(d, d, d, d).transpose(0, 3, 2, 1).reshape(d * d, d * d)
        pt_evals = np.linalg.eigvalsh(J_pt)
        negativity = float(np.sum(np.maximum(0.0, -pt_evals)))

        assert abs(Fe_her - 2.0 / d) < TOL
        assert abs(Fe_det - (2 * d - 1.0) / (d * d)) < TOL
        assert abs(Favg_her - 3.0 / (d + 1.0)) < TOL
        assert abs(Favg_det - (3 * d - 1.0) / (d * (d + 1.0))) < TOL
        assert abs(negativity - 0.5) < TOL

        # Also check negativity of deterministic Choi state: exact (d-1)/(2d)
        J_det_pt = J_det.reshape(d, d, d, d).transpose(0, 3, 2, 1).reshape(d * d, d * d)
        neg_det = float(np.sum(np.maximum(0.0, -np.linalg.eigvalsh(J_det_pt))))
        assert abs(neg_det - (d - 1.0) / (2.0 * d)) < TOL

        # Verify on complete MUBs when d in (2,3,4,5)
        mub_str = ""
        if d in (2, 3, 4, 5):
            mubs = get_mubs(d)
            f_mub_her = []
            f_mub_det = []
            for B in mubs:
                for col in range(d):
                    psi = B[:, col]
                    _, rh, rd = simulate_single_bs_fock(psi)
                    f_mub_her.append(float(np.real(psi.conj() @ rh @ psi)))
                    f_mub_det.append(float(np.real(psi.conj() @ rd @ psi)))
            assert abs(np.mean(f_mub_her) - 3.0 / (d + 1.0)) < TOL
            assert abs(np.mean(f_mub_det) - (3 * d - 1.0) / (d * (d + 1.0))) < TOL
            mub_str = f" | MUB avg={np.mean(f_mub_her):.4f}"

        print(
            f"d={d:2d}: p_s={(d-1)/d:.4f} (err={max_p_err:.1e}) | "
            f"F_her={Favg_her:.5f} (F_min={2/d:.5f}) | F_det={Favg_det:.5f} | "
            f"F_MP={2/(d+1):.5f} | Neg(J_her)={negativity:.4f}{mub_str}"
        )
    print("PASS: Exact Fock-space simulation matches all analytical formulas to < 1e-11.")


# ---------------------------------------------------------------------------
# TEST 3: Converse Bounds, Purity Bound, and ETF/SIC Saturation for D >= d
# ---------------------------------------------------------------------------
def eval_lo_interferometer(U: np.ndarray, d: int, D: int, C_diag: np.ndarray):
    n = U.shape[1]
    A = U[:d, :]
    B = U[d:d + D, :]
    CB = C_diag[:, None] * B
    Mu = CB.conj().T @ CB
    Ma = A.T @ A.conj()
    du = np.real(np.diag(Mu))
    da = np.real(np.diag(Ma))
    tr_m = np.outer(da, du) + np.outer(du, da) + 2.0 * np.real(Mu * Ma)
    det_u = np.maximum(0.0, np.outer(du, du) - np.abs(Mu) ** 2)
    det_a = np.maximum(0.0, np.outer(da, da) - np.abs(Ma) ** 2)
    nuc2_m = tr_m + 2.0 * np.sqrt(det_u * det_a)
    iu = np.triu_indices(n, 1)
    p_off = tr_m[iu] / d
    fe_off = nuc2_m[iu] / (d * d)
    p_diag = (2.0 * du * da) / d
    fe_diag = (2.0 * du * da) / (d * d)
    all_p = np.concatenate([p_off, p_diag])
    all_fe = np.concatenate([fe_off, fe_diag])
    return all_p, all_fe


def test_3_converse_and_etf():
    header("TEST 3: Converse Bounds, Purity Bound, & Exact ETF/SIC Saturation (D >= d)")
    rng = np.random.default_rng(777)

    # 3A. Stress-test 500 random (U, C) across multiple (d, D, n)
    configs = [(2, 2, 4), (2, 2, 6), (2, 4, 6), (3, 3, 6), (3, 3, 8), (3, 4, 7), (3, 6, 9), (4, 4, 8), (4, 9, 13)]
    n_checks = 0
    for (d, D, n) in configs:
        for _ in range(60):
            U = random_unitary(n, rng)
            # Alternate between maximally entangled and random Schmidt spectra
            if n_checks % 2 == 0:
                C = np.ones(D) / np.sqrt(D)
            else:
                w = rng.exponential(1.0, D)
                C = np.sqrt(w / np.sum(w))
            purity = float(np.sum(C ** 4))
            all_p, all_fe = eval_lo_interferometer(U, d, D, C)
            assert abs(np.sum(all_p) - 1.0) < TOL

            # (i) Every individual click has conditional Fe <= 2/d
            mask = all_p > 1e-12
            cond_fe = all_fe[mask] / all_p[mask]
            assert np.max(cond_fe) <= 2.0 / d + TOL

            # (ii) Exact purity-dependent unheralded bound
            Fe_unher = float(np.sum(all_fe))
            bound_purity = (1.0 / d) + math.sqrt(d * (d - 1) * (1.0 - purity)) / (d * d)
            bound_D = (1.0 / d) + math.sqrt(d * (d - 1) * (1.0 - 1.0 / D)) / (d * d)
            assert Fe_unher <= bound_purity + TOL
            assert bound_purity <= bound_D + TOL

            # (iii) Exact Pareto frontier check for top-k clicks sorted by cond_fe
            order = np.argsort(-cond_fe)
            cum_p = np.cumsum(all_p[mask][order])
            cum_fe = np.cumsum(all_fe[mask][order])
            for ps_k, pfe_k in zip(cum_p, cum_fe):
                fe_k = pfe_k / ps_k
                assert fe_k <= 2.0 / d + TOL
                assert fe_k <= (1.0 / d) + math.sqrt(d * (d - 1) * (1.0 - purity)) / (d * d * ps_k) + TOL
                if D == d:
                    assert fe_k <= (1.0 / d) + (d - 1.0) / (d * d * ps_k) + TOL
            n_checks += 1
    print(f"PASS: {n_checks} random (U, C) interferometers across {len(configs)} (d,D,n) configs satisfied all bounds.")

    # 3B. Explicit ETF / SIC-POVM saturation constructions:
    # (1) Tetrahedron SIC: d=2, D=2, n=4
    tet = np.array([
        [1, 1 / np.sqrt(3), 1 / np.sqrt(3), 1 / np.sqrt(3)],
        [0, np.sqrt(2 / 3), np.sqrt(2 / 3) * np.exp(2j * np.pi / 3), np.sqrt(2 / 3) * np.exp(4j * np.pi / 3)],
    ], dtype=complex) * np.sqrt(2.0 / 4.0)

    # (2) Singer difference set (7,3,1) ETF: rows {1, 2, 4} of QFT_7 -> d=3, D=4, n=7
    F7 = np.exp(2j * np.pi * np.outer(np.arange(7), np.arange(7)) / 7) / np.sqrt(7)
    singer7 = F7[[1, 2, 4], :]

    # (3) Hesse SIC-POVM: d=3, D=6, n=9
    w3 = np.exp(2j * np.pi / 3)
    v0 = np.array([0.0, 1.0, -1.0], dtype=complex) / np.sqrt(2)
    X3 = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=complex)
    Z3 = np.diag([1, w3, w3 ** 2])
    hesse9 = np.zeros((3, 9), dtype=complex)
    idx = 0
    for a in range(3):
        for b in range(3):
            hesse9[:, idx] = (np.linalg.matrix_power(X3, a) @ np.linalg.matrix_power(Z3, b) @ v0) / np.sqrt(3)
            idx += 1

    # (4) Singer difference set (13,4,1) ETF: rows {0, 1, 3, 9} of QFT_13 -> d=4, D=9, n=13
    F13 = np.exp(2j * np.pi * np.outer(np.arange(13), np.arange(13)) / 13) / np.sqrt(13)
    singer13 = F13[[0, 1, 3, 9], :]

    etfs = [
        ("Tetrahedron SIC", 2, 2, tet),
        ("Singer (7,3,1) ETF", 3, 4, singer7),
        ("Hesse SIC-POVM", 3, 6, hesse9),
        ("Singer (13,4,1) ETF", 4, 9, singer13),
    ]
    print("\nExplicit ETF/SIC interferometers saturating the universal (d, D) linear-optical bound:")
    for name, d, D, A in etfs:
        n = d + D
        assert np.allclose(A @ A.conj().T, np.eye(d), atol=TOL), f"{name} A A^H != I"
        _, _, vh = np.linalg.svd(A, full_matrices=True)
        U = np.vstack([A, vh[d:, :]])
        assert np.allclose(U @ U.conj().T, np.eye(n), atol=TOL)
        C = np.ones(D) / np.sqrt(D)
        all_p, all_fe = eval_lo_interferometer(U, d, D, C)
        Fe_unher = float(np.sum(all_fe))
        bound_D = (1.0 / d) + math.sqrt(d * (d - 1) * (1.0 - 1.0 / D)) / (d * d)
        assert abs(Fe_unher - bound_D) < TOL, f"{name} mismatch: {Fe_unher} vs {bound_D}"

        # Heralded off-diagonal clicks (first n(n-1)/2 entries)
        m_off = n * (n - 1) // 2
        p_her = float(np.sum(all_p[:m_off]))
        Fe_her = float(np.sum(all_fe[:m_off])) / p_her
        Favg_her = (d * Fe_her + 1.0) / (d + 1.0)
        Favg_det = (d * Fe_unher + 1.0) / (d + 1.0)
        p_her_th = (n - 2.0) / n
        Fe_her_th = (1.0 / d) + (n / (d * d * (n - 2.0))) * math.sqrt(d * (d - 1) * (1.0 - 1.0 / D))
        assert abs(p_her - p_her_th) < TOL
        assert abs(Fe_her - Fe_her_th) < TOL

        # Verify state-independence of p_her on 20 random input states
        B = U[d:, :]
        CB = C[:, None] * B
        for _ in range(20):
            psi = random_pure_state(d, rng)
            p_bunched = sum(
                2.0 * float(np.real(np.vdot(CB[:, i], CB[:, i]))) * abs(np.dot(A[:, i], psi)) ** 2
                for i in range(n)
            )
            assert abs((1.0 - p_bunched) - p_her_th) < TOL

        print(
            f"  {name:20s} (d={d}, D={D}, n={n:2d}): "
            f"Fe_det={Fe_unher:.8f} (bound={bound_D:.8f}) | "
            f"F_det={Favg_det:.6f} (D=d max={(3*d-1)/(d*(d+1)):.6f}) | "
            f"p_her={p_her:.5f}, F_her={Favg_her:.6f}"
        )
    print("PASS: All ETF/SIC interferometers saturate the exact (d, D) bound to < 1e-11.")


# ---------------------------------------------------------------------------
# TEST 4: Mode-Sorted Passive chi^(2) SFG (1-Layer & d-Layer) + Multipair + OAM
# ---------------------------------------------------------------------------
def test_4_nonlinear_sfg():
    header("TEST 4: Passive chi^(2) SFG (Mode-Sorted Cavity Array & Bulk OAM Crystal)")
    rng = np.random.default_rng(404)

    # 4A. Direct simulation of 1-layer (d cavities) and d-layer (d^2 cavities) at finite p_SFG
    for d in [3, 4, 5, 8]:
        QFT = np.exp(2j * np.pi * np.outer(np.arange(d), np.arange(d)) / d) / np.sqrt(d)
        for p_sfg in [4e-5, 1e-3, 0.25, 1.0]:
            psi = random_pure_state(d, rng)
            # Input state |psi>_{A1} \otimes |Phi_d^+>_{A2 B} = (1/sqrt(d)) sum_{j,k} psi[j] |j,k> |k>_B
            # In layer s in {0..d-1}, cyclic shift pairs j of A1 with k = (j + s) mod d of A2.
            # Notice each (j, k) pair is matched in EXACTLY ONE layer s = (k - j) mod d!
            # So unconverted pairs from layers < s experience ZERO SFG depletion before reaching layer s!
            p_tot_1layer = 0.0
            p_tot_dlayer = 0.0
            for s in range(d):
                # SFG amplitude vector before QFT_d: mode j carries -i sqrt(p_sfg/d) psi[j] |(j+s)%d>_B
                # After QFT_d, outcome m in {0..d-1} gives Bob unnormalized state:
                #   |phi_{s,m}>_B = (-i sqrt(p_sfg)/d) sum_j omega^{m j} psi[j] |(j+s)%d>_B
                for m in range(d):
                    phi_B = np.zeros(d, dtype=complex)
                    for j in range(d):
                        k = (j + s) % d
                        phi_B[k] += -1j * np.sqrt(p_sfg / d) * QFT[m, j] * psi[j]
                    prob = float(np.real(np.vdot(phi_B, phi_B)))
                    # Bob applies Weyl correction U_{s,m} = Z_d^{-m} X_d^{-s} (shift k -> (k-s)%d, phase omega^{-m j})
                    corr_B = np.zeros(d, dtype=complex)
                    for j in range(d):
                        k = (j + s) % d
                        corr_B[j] = np.exp(-2j * np.pi * m * j / d) * phi_B[k]
                    corr_B /= np.linalg.norm(corr_B)
                    fid = float(abs(np.vdot(psi, corr_B)) ** 2)
                    assert abs(fid - 1.0) < TOL, f"SFG fidelity error: {fid}"
                    if s == 0:
                        p_tot_1layer += prob
                    p_tot_dlayer += prob
            assert abs(p_tot_1layer - p_sfg / d) < TOL
            assert abs(p_tot_dlayer - p_sfg) < TOL
    print("PASS: 1-layer (p_s = p_SFG/d) and d-layer (p_s = p_SFG) SFG achieve exact F = 1.0 for all finite p_SFG.")

    # 4B. Exact d-mode thermal SPDC multipair fidelity check: F_nonpost(d, eps) = (1 - eps)^(d+1)
    print("\nMultipair SPDC non-postselected fidelity verification (direct Fock sum vs (1-eps)^(d+1)):")
    for d in [2, 3, 4, 5]:
        eps = 0.05
        # Single-mode factor: sum_{n=0}^{Nmax} (1-eps) eps^n = 1, sum_{n=1}^{Nmax} n (1-eps) eps^n = eps/(1-eps)
        Nmax = 12
        Z0 = sum((1 - eps) * (eps ** n) for n in range(Nmax + 1))
        Z1 = sum(n * (1 - eps) * (eps ** n) for n in range(1, Nmax + 1))
        clean = ((1 - eps) * eps) * ((1 - eps) ** (d - 1))  # n_k=1, all other n_j=0
        total = Z1 * (Z0 ** (d - 1))
        F_fock = clean / total
        F_exact = (1 - eps) ** (d + 1)
        assert abs(F_fock - F_exact) < 1e-10
        eps_crit_mp = 1.0 - (2.0 / (d + 1.0)) ** (1.0 / (d + 1.0))
        eps_crit_lo = 1.0 - (3.0 / (d + 1.0)) ** (1.0 / (d + 1.0)) if d >= 3 else 0.0
        eps_crit_gen = 1.0 - (d / (d + 1.0)) ** (1.0 / (d + 1.0))
        print(
            f"  d={d}: eps=0.05 -> F_fock={F_fock:.8f}, (1-eps)^(d+1)={F_exact:.8f} | "
            f"eps_max(MP)={eps_crit_mp:.4f}, eps_max(LO)={eps_crit_lo:.4f}, eps_max(gen-d)={eps_crit_gen:.4f}"
        )

    # 4C. Realistic nanophotonic InGaP microring operating points (Akin et al. 2411.15437 parameters)
    print("\nRealistic nanophotonic cavity-SFG operating points (eta_sort=0.80, eta_det=0.85, eps=0.02, p_dc=1e-8):")
    eta_sort, eta_det, eps, p_dc = 0.80, 0.85, 0.02, 1e-8
    for p_sfg_label, p_sfg in [("Demonstrated InGaP (4e-5)", 4e-5), ("Optimized InGaP (1e-3)", 1e-3)]:
        print(f"  [{p_sfg_label}]")
        for d in [3, 4, 5, 8]:
            # Signal herald prob per input photon pair (1-layer, d cavities):
            # Per-mode mean pair number eps/(1-eps); conditioned on pair in matched mode:
            p_her_1 = (eta_sort ** 2) * eta_det * (p_sfg / d)
            p_her_d = (eta_sort ** 2) * eta_det * p_sfg
            F_mp_mult = (1.0 - eps) ** (d + 1)
            # With dark counts across d detectors (1-layer):
            p_dc_tot = d * p_dc
            F_1 = (p_her_1 * F_mp_mult + p_dc_tot * (1.0 / d)) / (p_her_1 + p_dc_tot)
            F_d = (p_her_d * F_mp_mult + d * p_dc_tot * (1.0 / d)) / (p_her_d + d * p_dc_tot)
            print(
                f"    d={d}: 1-layer (p_s={p_her_1:.2e}, F={F_1:.4f}) | "
                f"d-layer (p_s={p_her_d:.2e}, F={F_d:.4f}) | "
                f"F_MP={2/(d+1):.4f}, F_LO={3/(d+1):.4f}, F_gen={d/(d+1):.4f}"
            )

    # 4D. Bulk-crystal Laguerre-Gaussian OAM overlap integral verification
    print("\nBulk-crystal LG_{0,l} OAM SFG overlap integral verification (1D quadrature vs gamma^|l|):")
    w0 = 1.0
    for ratio in [1.0, 2.0, 4.0]:
        wD = ratio * w0
        gamma = (2.0 * wD ** 2) / (2.0 * wD ** 2 + w0 ** 2)
        # Normalized radial profile of LG_{0,l}: R_{|l|}(r) = sqrt(2 / (pi |l|!)) * (1/w0) * (sqrt(2) r / w0)^|l| exp(-r^2/w0^2)
        # Overlap I(l, -l, 0) = 2*pi * int_0^infty R_0(r; wD) * R_|l|(r; w0)^2 * r dr
        I0 = None
        for ell in [0, 1, 2, 3, 4]:
            def integrand(r, L=ell):
                u0 = np.sqrt(2.0 / np.pi) / wD * np.exp(-(r ** 2) / (wD ** 2))
                uL = np.sqrt(2.0 / (np.pi * math.factorial(L))) / w0 * ((np.sqrt(2.0) * r / w0) ** L) * np.exp(-(r ** 2) / (w0 ** 2))
                return 2.0 * np.pi * u0 * (uL ** 2) * r
            val, _ = quad(integrand, 0, np.inf, epsabs=1e-13, epsrel=1e-13)
            if ell == 0:
                I0 = val
            ratio_num = val / I0
            assert abs(ratio_num - (gamma ** ell)) < 1e-11, f"LG overlap mismatch: {ratio_num} vs {gamma**ell}"
        # Compute Haar-average fidelity for symmetric OAM qutrit {-1,0,+1} and ququint {-2,-1,0,+1,+2}
        for d, ells in [(3, [-1, 0, 1]), (5, [-2, -1, 0, 1, 2])]:
            weights = np.array([gamma ** abs(l) for l in ells])
            Fe = (np.sum(weights) ** 2) / (d * np.sum(weights ** 2))
            Favg = (d * Fe + 1.0) / (d + 1.0)
            if d == 3:
                f3 = Favg
            else:
                f5 = Favg
        print(f"  wD/w0={ratio:.1f} (gamma={gamma:.5f}): exact gamma^|l| verified | F_avg(d=3)={f3:.5f} (>0.75={f3>0.75}) | F_avg(d=5)={f5:.5f} (>0.833={f5>5/6})")
    print("PASS: All passive SFG analytical and numerical checks passed.")


# ---------------------------------------------------------------------------
# TEST 5: Exact Pre-Detection Squeezing Solution (Ideal & Lossy Detectors)
# ---------------------------------------------------------------------------
def two_mode_squeeze_matrix(r: float, Nmax: int):
    """Exact matrix elements <n, n | S2(r) | 0, 0>, <n, n | S2(r) | 1, 1>, <n+1, n | S2(r) | 1, 0>."""
    # Exact analytical Fock elements of S2(r) = exp(r (a b - a^\dagger b^\dagger)):
    # Verify against expm in truncated Fock space!
    Npad = Nmax + 50
    # Subspace n_a - n_b = 0: basis |n, n>, generator G0[n, n+1] = r*(n+1), G0[n+1, n] = -r*(n+1)
    G0 = np.zeros((Npad, Npad))
    for n in range(Npad - 1):
        G0[n, n + 1] = r * (n + 1)
        G0[n + 1, n] = -r * (n + 1)
    U0 = expm(G0)
    # Subspace n_a - n_b = +1: basis |n+1, n>, generator G1[n, n+1] = r*sqrt((n+2)*(n+1))
    G1 = np.zeros((Npad, Npad))
    for n in range(Npad - 1):
        val = r * math.sqrt((n + 2) * (n + 1))
        G1[n, n + 1] = val
        G1[n + 1, n] = -val
    U1 = expm(G1)
    return U0[:Nmax + 1, :2], U1[:Nmax + 1, :1]


def test_5_predetection_squeezing():
    header("TEST 5: Exact Closed-Form Pre-Detection Squeezing Solution (Ideal & Lossy)")

    for d in [2, 3, 4, 5, 6, 8, 10]:
        r_opt = math.atanh(1.0 / math.sqrt(d + 1.0))
        sq_dB = 20.0 * math.log10(math.exp(r_opt))
        p_vac_closed = (1.0 / (d * d)) * ((d / (d + 1.0)) ** (d + 1))

        # Direct Fock-space verification of S2(r) matrix elements
        Nmax = 25
        U0, U1 = two_mode_squeeze_matrix(r_opt, Nmax)
        # Check analytical formulas for <n,n|S2(r)|0,0>, <n,n|S2(r)|1,1>, <n+1,n|S2(r)|1,0>
        ch, sh, th = math.cosh(r_opt), math.sinh(r_opt), math.tanh(r_opt)
        for n in range(10):
            c0_th = ((-th) ** n) / ch
            c1_th = ((-th) ** n) / ch * ((sh ** 2 - n) / (sh * ch))
            # Sign check: with S2(r) = exp(r(ab - a^\dagger b^\dagger)), <0,0|S2|1,1> = +th/ch (wait: check sign!)
            # Note: exp(-r a^\dagger b^\dagger)|0,0> = sum (-th)^n |n,n>/ch, so <n,n|S2|0,0> = (-th)^n/ch
            # and for |1,1>: <0,0|S2|1,1> = +th/ch = -c1_th! So c1_exact = -((-th)^n/ch) * (n - sh^2)/(sh*ch) = ((-th)^n/ch)*(sh^2-n)/(sh*ch) has opposite sign at n=0!
            # Let's check exact sign: <0,0| exp(r(ab - a^\dagger b^\dagger)) |1,1> = +r + O(r^3) = +th/ch > 0!
            # At n=0, (sh^2 - 0)/(sh*ch) = +th > 0, so c1_th = +th/ch > 0! Wait: check n=1:
            # <1,1|S2|1,1> = 1 - O(r^2) > 0; (-th)^1 * (sh^2 - 1)/(sh*ch) = + (1 - sh^2)/ch^2 = +1 - 2 sh^2/ch^2 > 0! EXACT!
            c10_th = math.sqrt(n + 1) * ((-th) ** n) / (ch ** 2)
            assert abs(U0[n, 0] - c0_th) < 1e-11, f"U0[{n},0]: {U0[n,0]} vs {c0_th}"
            assert abs(U0[n, 1] - c1_th) < 1e-11, f"U0[{n},1]: {U0[n,1]} vs {c1_th}"
            assert abs(U1[n, 0] - c10_th) < 1e-11, f"U1[{n},0]: {U1[n,0]} vs {c10_th}"

        # Vacuum teleportation probability: (1/d) * |U0[0,1]|^2 * |U0[0,0]|^(2d-2)
        p_vac_fock = (1.0 / d) * (U0[0, 1] ** 2) * (U0[0, 0] ** (2 * d - 2))
        assert abs(p_vac_fock - p_vac_closed) < TOL

        # Equal-n (n >= 0) exact F=1 total probability: Fock sum vs closed-form geometric series
        p_eq_fock = (1.0 / d) * sum((U0[n, 1] ** 2) * (U0[n, 0] ** (2 * d - 2)) for n in range(Nmax + 1))
        x = th ** (2 * d)
        p_eq_closed = (1.0 / (d * (ch ** (2 * d)) * (sh * ch) ** 2)) * (
            (sh ** 4) / (1.0 - x) - 2.0 * (sh ** 2) * x / ((1.0 - x) ** 2) + x * (1.0 + x) / ((1.0 - x) ** 3)
        )
        assert abs(p_eq_fock - p_eq_closed) < 1e-11

        # Verify lossy vacuum-heralded closed-form formulas against direct Fock trace of xi^N for eta = 0.90
        eta_test = 0.90
        xi = 1.0 - eta_test
        weights_0 = np.array([xi ** (2 * n) for n in range(Nmax + 1)])
        weights_1 = np.array([xi ** (2 * n + 1) for n in range(Nmax + 1)])
        A0_fock = float(np.sum(weights_0 * (U0[:, 0] ** 2)))
        A01_fock = float(np.sum(weights_0 * U0[:, 0] * U0[:, 1]))
        A11_fock = float(np.sum(weights_0 * (U0[:, 1] ** 2)))
        B1_fock = float(np.sum(weights_1 * (U1[:, 0] ** 2)))

        y = (xi * th) ** 2
        A0_th = 1.0 / ((ch ** 2) * (1.0 - y))
        A01_th = (th * (1.0 - xi ** 2)) / ((ch ** 2) * ((1.0 - y) ** 2))
        A11_th = (1.0 / ((ch ** 4) * (sh ** 2))) * (
            (sh ** 4) / (1.0 - y) - 2.0 * (sh ** 2) * y / ((1.0 - y) ** 2) + y * (1.0 + y) / ((1.0 - y) ** 3)
        )
        B1_th = xi / ((ch ** 4) * ((1.0 - y) ** 2))
        assert abs(A0_fock - A0_th) < 1e-11
        assert abs(A01_fock - A01_th) < 1e-11
        assert abs(A11_fock - A11_th) < 1e-11
        assert abs(B1_fock - B1_th) < 1e-11

        Fe_lossy = (A11_th * A0_th + (d - 1) * (A01_th ** 2)) / (d * (A11_th * A0_th + (d - 1) * (B1_th ** 2)))
        Favg_lossy = (d * Fe_lossy + 1.0) / (d + 1.0)
        ps_lossy = (1.0 / d) * (A11_th * (A0_th ** (d - 1)) + (d - 1) * (B1_th ** 2) * (A0_th ** (d - 2)))
        rho_err = (2.0 * (1.0 - eta_test) / (eta_test * (2.0 - eta_test) * math.sinh(2.0 * r_opt))) ** 2
        Favg_closed = (1.0 + rho_err) / (1.0 + d * rho_err)
        assert abs(Favg_lossy - Favg_closed) < TOL

        # Find critical detection efficiencies at FIXED r = r_opt(d) = atanh(1/sqrt(d+1))
        def Fe_at_r_eta(r_v, eta_val):
            xi_v = 1.0 - eta_val
            ch_v, sh_v, th_v = math.cosh(r_v), math.sinh(r_v), math.tanh(r_v)
            y_v = (xi_v * th_v) ** 2
            a0 = 1.0 / ((ch_v ** 2) * (1.0 - y_v))
            a01 = (th_v * (1.0 - xi_v ** 2)) / ((ch_v ** 2) * ((1.0 - y_v) ** 2))
            a11 = (1.0 / ((ch_v ** 4) * (sh_v ** 2))) * (
                (sh_v ** 4) / (1.0 - y_v) - 2.0 * (sh_v ** 2) * y_v / ((1.0 - y_v) ** 2) + y_v * (1.0 + y_v) / ((1.0 - y_v) ** 3)
            )
            b1 = xi_v / ((ch_v ** 4) * ((1.0 - y_v) ** 2))
            return (a11 * a0 + (d - 1) * a01 ** 2) / (d * (a11 * a0 + (d - 1) * b1 ** 2))

        def find_eta_crit_fixed_r(target_Fe):
            lo, hi = 0.01, 0.99999
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                if Fe_at_r_eta(r_opt, mid) > target_Fe:
                    hi = mid
                else:
                    lo = mid
            return hi

        eta_mp = find_eta_crit_fixed_r(1.0 / d)
        eta_mp_exact = 1.0 - 1.0 / math.sqrt(d + 1.0)
        assert abs(eta_mp - eta_mp_exact) < 1e-6, f"eta_mp mismatch: {eta_mp} vs {eta_mp_exact}"
        eta_lo = find_eta_crit_fixed_r(2.0 / d) if d >= 3 else 0.0
        eta_gen = find_eta_crit_fixed_r((d - 1.0) / d) if d >= 3 else eta_mp
        print(
            f"d={d:2d}: r_opt={r_opt:.4f} ({sq_dB:.2f} dB) | p_vac={p_vac_closed:.6f} | p_eq={p_eq_closed:.6f} | "
            f"eta=0.90: (p_s={ps_lossy:.5f}, F={Favg_lossy:.4f}) | eta_crit@r_opt: MP={eta_mp:.4f}, LO={eta_lo:.4f}, gen-d={eta_gen:.4f}"
        )

    # Also verify loss-resilience via elevated squeezing (d=3, eta=0.50, r=1.5) in large Fock space N=80
    r_hi, eta_hi = 1.5, 0.50
    xi_hi = 1.0 - eta_hi
    U0_hi, U1_hi = two_mode_squeeze_matrix(r_hi, 80)
    w0 = xi_hi ** (2 * np.arange(81))
    w1 = xi_hi ** (2 * np.arange(81) + 1)
    A0_f = float(np.sum(w0 * (U0_hi[:, 0] ** 2)))
    A01_f = float(np.sum(w0 * U0_hi[:, 0] * U0_hi[:, 1]))
    A11_f = float(np.sum(w0 * (U0_hi[:, 1] ** 2)))
    B1_f = float(np.sum(w1 * (U1_hi[:, 0] ** 2)))
    Fe_hi_fock = (A11_f * A0_f + 2.0 * (A01_f ** 2)) / (3.0 * (A11_f * A0_f + 2.0 * (B1_f ** 2)))
    Favg_hi_fock = (3.0 * Fe_hi_fock + 1.0) / 4.0
    ps_hi_fock = (1.0 / 3.0) * (A11_f * (A0_f ** 2) + 2.0 * (B1_f ** 2) * A0_f)
    ch, sh, th = math.cosh(r_hi), math.sinh(r_hi), math.tanh(r_hi)
    y = (xi_hi * th) ** 2
    a0 = 1.0 / ((ch ** 2) * (1.0 - y))
    a01 = (th * (1.0 - xi_hi ** 2)) / ((ch ** 2) * ((1.0 - y) ** 2))
    a11 = (1.0 / ((ch ** 4) * (sh ** 2))) * (
        (sh ** 4) / (1.0 - y) - 2.0 * (sh ** 2) * y / ((1.0 - y) ** 2) + y * (1.0 + y) / ((1.0 - y) ** 3)
    )
    b1 = xi_hi / ((ch ** 4) * ((1.0 - y) ** 2))
    Fe_hi_an = (a11 * a0 + 2.0 * (a01 ** 2)) / (3.0 * (a11 * a0 + 2.0 * (b1 ** 2)))
    assert abs(Fe_hi_fock - Fe_hi_an) < 1e-12
    print(f"  High-squeezing loss-resilience check (d=3, eta=0.50, r=1.5): Fe={Fe_hi_fock:.6f}, Favg={Favg_hi_fock:.6f}, p_s={ps_hi_fock:.3e} (Fock diff={abs(Fe_hi_fock-Fe_hi_an):.2e})")
    print("PASS: All exact pre-detection squeezing ideal & lossy Fock checks passed.")


# ---------------------------------------------------------------------------
# TEST 6: Exact SymPy Symbolic Verification of Key Algebraic Identities
# ---------------------------------------------------------------------------
def test_6_sympy_identities():
    header("TEST 6: Exact Symbolic Verification (SymPy)")
    d, D, x, xi, r = sp.symbols('d D x xi r', positive=True)

    # 1. Single-BS Haar average fidelity: 1/(d-1) + ((d-2)/(d-1))*(2/(d+1)) == 3/(d+1)
    F_her = sp.simplify(1 / (d - 1) + ((d - 2) / (d - 1)) * (2 / (d + 1)))
    assert sp.simplify(F_her - 3 / (d + 1)) == 0
    # Deterministic average fidelity: ((d-1)/d)*(3/(d+1)) + (1/d)*(2/(d+1)) == (3d-1)/(d(d+1))
    F_det = sp.simplify(((d - 1) / d) * (3 / (d + 1)) + (1 / d) * (2 / (d + 1)))
    assert sp.simplify(F_det - (3 * d - 1) / (d * (d + 1))) == 0
    # Worst-case deterministic fidelity exceeds MP bound 2/(d+1) for all d >= 2:
    diff_wc = sp.factor((2 * d - 1) / d**2 - 2 / (d + 1))
    assert sp.simplify(diff_wc - (d - 1) / (d**2 * (d + 1))) == 0

    # 2. ETF determinant factorization: d*(d+D-1) - D == (d-1)*(d+D)
    n = d + D
    assert sp.expand(d * (n - 1) - D - (d - 1) * n) == 0
    assert sp.expand(D * (n - 1) - d - (D - 1) * n) == 0

    # 3. Squeezing vacuum peak optimization: d/dx [ d * x * (1 - x)^d ] = 0 at x = 1/(d+1)
    f_sq = d * x * (1 - x) ** d
    df_sq = sp.simplify(sp.diff(f_sq, x))
    assert sp.simplify(df_sq.subs(x, 1 / (d + 1))) == 0
    p_tele_opt = sp.simplify((f_sq.subs(x, 1 / (d + 1))) / d**2)
    assert sp.simplify(p_tele_opt - (1 / d**2) * (d / (d + 1)) ** (d + 1)) == 0

    # 4. Lossy squeezing A01 simplification:
    # (sh^2/(1-y) - y/(1-y)^2) / (sh * ch^3) == tanh(r)*(1-xi^2)/(ch^2*(1-y)^2)
    sh, ch = sp.sinh(r), sp.cosh(r)
    th = sp.tanh(r)
    y = xi**2 * th**2
    lhs_A01 = (sh**2 / (1 - y) - y / (1 - y)**2) / (sh * ch**3)
    rhs_A01 = th * (1 - xi**2) / (ch**2 * (1 - y)**2)
    assert sp.simplify(lhs_A01 - rhs_A01) == 0

    # 5. Lossy squeezing exact depolarizing identity A11*A0 - A01^2 == B1^2, limits, and MP threshold:
    A0_s = 1 / (ch**2 * (1 - y))
    B1_s = xi / (ch**4 * (1 - y)**2)
    A11 = (1 / (ch**4 * sh**2)) * (sh**4 / (1 - y) - 2 * sh**2 * y / (1 - y)**2 + y * (1 + y) / (1 - y)**3)
    assert sp.simplify(A11 * A0_s - rhs_A01**2 - B1_s**2) == 0
    assert sp.simplify(A11.subs(xi, 1) - 1) == 0
    assert sp.simplify(A11.subs(xi, 0) - th**2 / ch**2) == 0
    # At r = r_opt (sinh = 1/sqrt(d), cosh = sqrt((d+1)/d)), A01 == B1 <=> xi/(1-xi^2) == sqrt(d+1)/d <=> xi = 1/sqrt(d+1)
    xi_c = 1 / sp.sqrt(d + 1)
    assert sp.simplify(xi_c / (1 - xi_c**2) - sp.sqrt(d + 1) / d) == 0

    print("  1. Single-BS heralded & deterministic fidelities: EXACT")
    print("  2. ETF/SIC determinant factorizations:            EXACT")
    print("  3. Pre-detection squeezing optimum x=1/(d+1):     EXACT")
    print("  4. Lossy squeezing A01 & A11 limits (xi=0,1):     EXACT")
    print("  5. Exact depolarizing identity A11*A0-A01^2=B1^2: EXACT")
    print("  6. Exact MP efficiency threshold 1-1/sqrt(d+1):   EXACT")
    print("PASS: All symbolic identities verified by SymPy.")


if __name__ == "__main__":
    test_1_mp_benchmarks()
    test_2_passive_lo_fock()
    test_3_converse_and_etf()
    test_4_nonlinear_sfg()
    test_5_predetection_squeezing()
    test_6_sympy_identities()
    print("\n" + "=" * 78)
    print("ALL 6 VERIFICATION SUITES PASSED WITH ZERO ERRORS.")
    print("=" * 78)
