#!/usr/bin/env python3
"""
Standalone verification suite for PC-14211:
"Redundancy scaling in a partly mixed environment at large system entropy"

Verifies all analytic theorems, exact identities, explicit bounds, canonical
physical models (diagonal phases / MUBs, shift unitaries, continuous site types),
infinite-dimensional / heavy-tailed pointer distributions, and counterexamples
(deterministic d_E = 2 hierarchical qubit bath, d_E = 3 mixedness-enhanced dark-
subspace waking, zero-redundancy collapse, and cross-type cancellation).
"""

import math
import numpy as np
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
from scipy.integrate import quad


def mm(*mats):
    """Chained matrix multiplication via np.matmul."""
    res = mats[0]
    for m in mats[1:]:
        res = np.matmul(res, m)
    return res

def h2(p):
    """Binary entropy in nats."""
    p = np.asarray(p, dtype=float)
    out = np.zeros_like(p)
    m = (p > 0.0) & (p < 1.0)
    pm = p[m]
    out[m] = -pm * np.log(pm) - (1.0 - pm) * np.log(1.0 - pm)
    return float(out) if out.ndim == 0 else out


def shannon_entropy(probs):
    """Shannon entropy in nats."""
    p = np.asarray(probs, dtype=float)
    p = p[p > 0.0]
    return float(-np.sum(p * np.log(p)))


def vn_entropy(mat):
    """Von Neumann entropy in nats."""
    ev = eigvalsh(0.5 * (mat + mat.conj().T))
    ev = ev[ev > 1e-15]
    return float(-np.sum(ev * np.log(ev)))


def rel_entropy_to_pi(mat):
    """D(mat || I/d) = ln(d) - S(mat)."""
    d = mat.shape[0]
    return math.log(d) - vn_entropy(mat)


def haar_unitary(rng, d):
    """Draw a Haar-random unitary in U(d) via QR decomposition."""
    z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    q, r = np.linalg.qr(z)
    diag = np.diag(r)
    ph = diag / np.where(np.abs(diag) > 0, np.abs(diag), 1.0)
    return q * ph[None, :]


def clipped_profile(probs, u):
    """L_H(u) = sum_s p_s min(-ln p_s, u)."""
    p = np.asarray(probs, dtype=float)
    p = p[p > 0.0]
    return float(np.sum(p * np.minimum(-np.log(p), u)))


def conv_bin(a, b):
    """Binary convolution a * b = a(1-b) + (1-a)b."""
    return a * (1.0 - b) + (1.0 - a) * b


def check_1_exact_identity_and_universal_bounds():
    print("=" * 72)
    print("CHECK 1: Theorem 1 — Exact Pure-Dephasing Identity, Clipped Bound, Concavity")
    print("=" * 72)
    rng = np.random.default_rng(1421101)

    # 1A. Exact identity I(S:F; rho) = sum_{k in F}(ln d - h_k) - D(tau_F || pi^m) + D_disc
    max_id_err = 0.0
    max_disc_ub_violation = -1e9
    n_id_trials = 0
    for d in [2, 3]:
        for trial in range(15):
            D_S = 3
            N = 4
            m = 2
            psi = rng.normal(size=(D_S, 2)) + 1j * rng.normal(size=(D_S, 2))
            rho_S0 = mm(psi, psi.conj().T)
            rho_S0 /= np.trace(rho_S0)
            p_s = np.real(np.diag(rho_S0))
            H_S = shannon_entropy(p_s)

            rhos = [np.diag(rng.dirichlet(np.ones(d))) for _ in range(N)]
            hs = [vn_entropy(r) for r in rhos]
            Uks = [[haar_unitary(rng, d) for _ in range(D_S)] for _ in range(N)]

            dimF = d ** m
            rho_SF = np.zeros((D_S * dimF, D_S * dimF), dtype=complex)
            rho_S_E = np.zeros((D_S, D_S), dtype=complex)
            rho_S_Ec = np.zeros((D_S, D_S), dtype=complex)
            rho_F = np.zeros((dimF, dimF), dtype=complex)

            for s in range(D_S):
                for t in range(D_S):
                    gam_Ec = 1.0 + 0j
                    for k in range(m, N):
                        gam_Ec *= np.trace(mm(Uks[k][s], rhos[k], Uks[k][t].conj().T))
                    gam_F = 1.0 + 0j
                    for k in range(m):
                        gam_F *= np.trace(mm(Uks[k][s], rhos[k], Uks[k][t].conj().T))
                    rho_S_Ec[s, t] = rho_S0[s, t] * gam_Ec
                    rho_S_E[s, t] = rho_S0[s, t] * gam_Ec * gam_F
                    block = mm(Uks[0][s], rhos[0], Uks[0][t].conj().T)
                    for k in range(1, m):
                        block = np.kron(block, mm(Uks[k][s], rhos[k], Uks[k][t].conj().T))
                    rho_SF[s * dimF:(s + 1) * dimF, t * dimF:(t + 1) * dimF] = (
                        rho_S0[s, t] * gam_Ec * block
                    )
                    if s == t:
                        rho_F += p_s[s] * block

            I_exact = vn_entropy(rho_S_E) + vn_entropy(rho_F) - vn_entropy(rho_SF)
            D_rel = m * math.log(d) - vn_entropy(rho_F)
            disc = vn_entropy(rho_S_E) - vn_entropy(rho_S_Ec)
            I_formula = sum(math.log(d) - hs[k] for k in range(m)) - D_rel + disc
            max_id_err = max(max_id_err, abs(I_exact - I_formula))

            # Check 0 <= disc <= H_S - S(rho_S_Ec)
            assert disc >= -1e-13, f"Negative discord: {disc}"
            max_disc_ub_violation = max(
                max_disc_ub_violation, disc - (H_S - vn_entropy(rho_S_Ec))
            )

            # Check relative entropy chain rule: D(rho_F || pi^m) = sum_k D(rho_k || pi) + I_tot
            sum_D1 = 0.0
            for k in range(m):
                bar_k = sum(p_s[s] * (mm(Uks[k][s], rhos[k], Uks[k][s].conj().T)) for s in range(D_S))
                sum_D1 += rel_entropy_to_pi(bar_k)
            I_tot = D_rel - sum_D1
            assert I_tot >= -1e-13, f"Negative total correlation: {I_tot}"
            n_id_trials += 1

    print(f"  [1A] Exact identity tested over {n_id_trials} coherent heterogeneous instances:")
    print(f"       max |I_exact - I_formula| = {max_id_err:.3e} (threshold < 1e-12)")
    print(f"       max (disc - (H_S - S(rho_S^{{E\\F}}))) = {max_disc_ub_violation:.3e} (<= 0)")
    assert max_id_err < 1e-12
    assert max_disc_ub_violation <= 1e-12

    # 1B. Universal clipped-profile upper bound: chi(S:F) <= L_H(sum_{k in F}(ln d - h_k)) + 1/e
    max_clip_excess = -1e9
    for trial in range(250):
        d = int(rng.choice([2, 3]))
        m = 2 if d == 2 else 1
        D_S = int(rng.integers(3, 8))
        p_s = rng.dirichlet(np.ones(D_S) * 0.4)
        rhos = [np.diag(rng.dirichlet(np.ones(d))) for _ in range(m)]
        hs = [vn_entropy(r) for r in rhos]
        Uks = [[haar_unitary(rng, d) for _ in range(D_S)] for _ in range(m)]
        dimF = d ** m
        rho_F = np.zeros((dimF, dimF), dtype=complex)
        for s in range(D_S):
            blk = mm(Uks[0][s], rhos[0], Uks[0][s].conj().T)
            for k in range(1, m):
                blk = np.kron(blk, mm(Uks[k][s], rhos[k], Uks[k][s].conj().T))
            rho_F += p_s[s] * blk
        chi = vn_entropy(rho_F) - sum(hs)
        cap = sum(math.log(d) - hk for hk in hs)
        ub = clipped_profile(p_s, cap) + math.exp(-1.0)
        max_clip_excess = max(max_clip_excess, chi - ub)
    print(f"  [1B] Universal clipped bound over 250 random instances:")
    print(f"       max (chi - (L_H(C) + 1/e)) = {max_clip_excess:+.6f} (must be <= 0)")
    assert max_clip_excess <= 1e-12

    # 1C. Universal concavity of E_{F_m}[chi(S:F_m; rho)] by exact subset enumeration (N=6, d=2)
    N = 6
    D_S = 5
    p_s = rng.dirichlet(np.ones(D_S))
    rho_h = np.diag([0.75, 0.25])
    h_val = vn_entropy(rho_h)
    # Create correlated non-commuting unitaries across sites (deliberately NOT independent!)
    base_U = [haar_unitary(rng, 2) for _ in range(D_S)]
    Uks = []
    for k in range(N):
        pert = haar_unitary(rng, 2)
        Uks.append([mm(pert, base_U[(s + (k // 2)) % D_S]) for s in range(D_S)])
    from itertools import combinations
    for label, rho_in, h_in in [("pure", np.diag([1.0, 0.0]), 0.0), ("mixed", rho_h, h_val)]:
        mean_chi = [0.0]
        for m in range(1, N + 1):
            tot = 0.0
            combs = list(combinations(range(N), m))
            for F in combs:
                dimF = 1 << m
                bar = np.zeros((dimF, dimF), dtype=complex)
                for s in range(D_S):
                    blk = mm(Uks[F[0]][s], rho_in, Uks[F[0]][s].conj().T)
                    for idx in F[1:]:
                        blk = np.kron(blk, mm(Uks[idx][s], rho_in, Uks[idx][s].conj().T))
                    bar += p_s[s] * blk
                tot += vn_entropy(bar) - m * h_in
            mean_chi.append(tot / len(combs))
        diffs = np.diff(mean_chi)
        ddiffs = np.diff(diffs)
        print(f"  [1C] Exact concavity ({label}, N=6 correlated non-commuting): "
              f"min(Delta)={np.min(diffs):.6f}, max(Delta^2)={np.max(ddiffs):.3e}")
        assert np.min(diffs) >= -1e-12
        assert np.max(ddiffs) <= 1e-12
    print("  CHECK 1 PASSED.\n")


def check_2_decoherence_and_infinite_dim_pointer():
    print("=" * 72)
    print("CHECK 2: Theorem 2 & Lemma 4.1 — Dimension-Free Decoherence, Bounds, L^1-AEP")
    print("=" * 72)
    rng = np.random.default_rng(1421102)

    # 2A. Explicit decoherence exponent bound: 1 - kappa >= 0.5 * (chi / (ln d + 2))^4
    min_margin = 1e9
    n_tested = 0
    for d in [2, 3, 4, 5]:
        for _ in range(600):
            K = int(rng.integers(2, 7))
            ws = rng.dirichlet(np.ones(K))
            Us = [haar_unitary(rng, d) for _ in range(K)]
            evals = rng.dirichlet(np.ones(d) * 0.5)
            rho = np.diag(evals)
            h_rho = shannon_entropy(evals)
            sigma = sum(w * (mm(U, rho, U.conj().T)) for w, U in zip(ws, Us))
            chi = max(vn_entropy(sigma) - h_rho, 0.0)
            kappa = 0.0
            for i in range(K):
                for j in range(K):
                    kappa += ws[i] * ws[j] * abs(np.trace(mm(Us[i], rho, Us[j].conj().T)))
            lb = 0.5 * (chi / (math.log(d) + 2.0)) ** 4
            min_margin = min(min_margin, (1.0 - kappa) - lb)
            n_tested += 1
    print(f"  [2A] Decoherence bound tested on {n_tested} random ensembles (d=2..5):")
    print(f"       min [(1 - kappa) - 0.5*(chi/(ln d + 2))^4] = {min_margin:.6e} (must be >= 0)")
    assert min_margin >= -1e-12

    # 2B. Universal surprisal variance bound: Var(-ln lambda) <= 4*d / e^2
    max_ratio = 0.0
    for d in [2, 3, 4, 5, 10]:
        bound = 4.0 * d / (math.e ** 2)
        for alpha_dir in [0.05, 0.5, 2.0]:
            for _ in range(300):
                lam = rng.dirichlet(np.ones(d) * alpha_dir)
                nz = lam[lam > 0]
                surp = -np.log(nz)
                mean_s = float(np.sum(nz * surp))
                var_s = float(np.sum(nz * (surp - mean_s) ** 2))
                max_ratio = max(max_ratio, var_s / bound)
    print(f"  [2B] Universal surprisal variance bound over 4500 spectra (d=2..10):")
    print(f"       max [Var(-ln lambda) / (4d/e^2)] = {max_ratio:.6f} (must be <= 1)")
    assert max_ratio <= 1.0 + 1e-12

    # 2C. Exact block-pinching bound on coherent states
    max_pinch_excess = -1e9
    for _ in range(300):
        D_S = 12
        psi = rng.normal(size=(D_S, 3)) + 1j * rng.normal(size=(D_S, 3))
        omega = mm(psi, psi.conj().T)
        omega /= np.trace(omega)
        p_s = np.real(np.diag(omega))
        H_S = shannon_entropy(p_s)
        S_w = vn_entropy(omega)
        # Keep top 6 states in T
        order = np.argsort(-p_s)
        T_idx = order[:6]
        Tc_idx = order[6:]
        q_T = float(np.sum(p_s[T_idx]))
        w_T = omega[np.ix_(T_idx, T_idx)] / q_T
        p_T = p_s[T_idx] / q_T
        tail_ent = float(-np.sum(p_s[Tc_idx] * np.log(np.maximum(p_s[Tc_idx], 1e-300))))
        ub = q_T * (shannon_entropy(p_T) - vn_entropy(w_T)) + tail_ent + math.log(2)
        max_pinch_excess = max(max_pinch_excess, (H_S - S_w) - ub)
    print(f"  [2C] Exact block-pinching bound over 300 coherent states (D=12):")
    print(f"       max [(H_S - S(omega)) - UB] = {max_pinch_excess:+.6f} (must be <= 0)")
    assert max_pinch_excess <= 1e-12

    # 2D. Infinite-dimensional geometric pointer (D = inf) satisfies L^1-AEP: 1 - g_H(1) -> 0
    # p_k = (1 - r) r^k, k = 0, 1, 2, ... ; H = -ln(1-r) - r/(1-r) ln(r)
    print("  [2D] Infinite-dimensional geometric pointer (D = infinity): L^1-AEP convergence:")
    prev_l1 = 1e9
    for eps in [1e-2, 1e-4, 1e-6, 1e-8]:
        r = 1.0 - eps
        H_geo = -math.log(eps) - (r / eps) * math.log(r)
        # -ln p_k = -ln(eps) + k*(-ln r) > H_geo  iff  k > k0 := r/eps (exact!)
        # Wait: -ln p_k - H_geo = (-ln r)*(k - r/eps). Sum over k >= ceil(r/eps):
        k_start = math.ceil(r / eps)
        # Exact closed-form sum_{k >= k_start} (1-r) r^k (k - r/eps) = r^{k_start} * (k_start - r/eps + r/eps) = r^{k_start} * (k_start + r/eps - r/eps)...
        # Carefully: sum_{k >= K} (1-r) r^k k = r^K (K + r/(1-r)), sum_{k >= K} (1-r) r^k = r^K
        excess_sum = (r ** k_start) * ((k_start - r / eps) + r / eps) * (-math.log(r))
        # Exact value of (1 - g_H(1)) = excess_sum / H_geo, and E[|X_H - 1|] = 2*(1 - g_H(1))
        one_minus_g1 = excess_sum / H_geo
        l1_err = 2.0 * one_minus_g1
        print(f"       eps={eps:.0e}: H={H_geo:8.3f}, 1 - g_H(1) = {one_minus_g1:.6f}, E[|X_H - 1|] = {l1_err:.6f}")
        assert l1_err < prev_l1
        prev_l1 = l1_err
    assert prev_l1 < 0.05

    # 2E. Super-exponential heavy tail (p_0 = 1 - alpha_H, D_H = exp(H/alpha_H)) violates L^1-AEP & pure calibration
    print("  [2E] Super-exponential heavy tail (alpha_H = 1/ln H, ln D_H = H ln H): g_H(t) -> 0:")
    for H_target in [50.0, 500.0, 5000.0, 50000.0]:
        alpha_H = 1.0 / math.log(H_target)
        # H_actual = h2(alpha_H) + alpha_H * ln(D_H) = h2(alpha_H) + H_target
        H_act = h2(alpha_H) + H_target
        # For fixed t = 2.0: -ln p_0 = -ln(1-alpha_H) < t*H_act; -ln(alpha_H/D_H) = H_target/alpha_H - ln(alpha_H) > t*H_act
        t_val = 2.0
        g_t = ((1.0 - alpha_H) * (-math.log(1.0 - alpha_H)) + alpha_H * t_val * H_act) / H_act
        print(f"       H={H_act:9.2f}, alpha_H={alpha_H:.5f}: g_H(2.0) = {g_t:.6f} (converges to 0)")
    assert g_t < 0.2
    print("  CHECK 2 PASSED.\n")


def check_3_continuous_site_types_and_binary_test():
    print("=" * 72)
    print("CHECK 3: Theorem 4 — Continuous Site-Type Rate & Deterministic Binary-Test Bounds")
    print("=" * 72)
    rng = np.random.default_rng(1421103)

    # 3A. Deterministic binary-test bounds (Eq. 3): L_H(C) - C*e - ln(1+e^C b) - ln 2 <= chi <= L_H(C) + Delta + 1/e
    # Test on non-commuting qubit ensemble with D_S = 8, m = 2
    D_S = 8
    p_s = rng.dirichlet(np.ones(D_S))
    rho_h = np.diag([0.85, 0.15])
    h_val = vn_entropy(rho_h)
    Uks = [[haar_unitary(rng, 2) for _ in range(D_S)] for _ in range(2)]
    taus = [np.kron(mm(Uks[0][s], rho_h, Uks[0][s].conj().T),
                    mm(Uks[1][s], rho_h, Uks[1][s].conj().T)) for s in range(D_S)]
    bar_tau = sum(p_s[s] * taus[s] for s in range(D_S))
    chi = vn_entropy(bar_tau) - 2.0 * h_val
    # Use sigma = pi^{otimes 2} = I/4, C = 2*(ln 2 - h_val), Delta = 0
    C = 2.0 * (math.log(2) - h_val)
    # Pretty-good / eigen-projector effects A_s = top rank-1 projector of tau_s
    As = []
    for s in range(D_S):
        vals, vecs = np.linalg.eigh(taus[s])
        v = vecs[:, -1:]
        As.append(mm(v, v.conj().T))
    e_err = sum(p_s[s] * (1.0 - float(np.real(np.trace(mm(As[s], taus[s]))))) for s in range(D_S))
    b_err = sum(p_s[s] * p_s[t] * float(np.real(np.trace(mm(As[s], taus[t]))))
                for s in range(D_S) for t in range(D_S) if s != t)
    lb = clipped_profile(p_s, C) - C * e_err - math.log(1.0 + math.exp(C) * b_err) - math.log(2)
    ub = clipped_profile(p_s, C) + math.exp(-1.0)
    print(f"  [3A] Deterministic two-sided bound (non-commuting D=8, m=2):")
    print(f"       LB = {lb:.6f} <= chi = {chi:.6f} <= UB = {ub:.6f}")
    assert lb <= chi + 1e-12 and chi <= ub + 1e-12

    # 3B. Continuous site-type distribution: theta_k ~ Unif[0, pi/2], U_{k,s} = exp(-i theta_k sigma_y) or I
    # Specifically at angle theta, site applies R_y(theta) or R_y(-theta) with prob 1/2 each (non-commuting across theta!),
    # and site-dependent mixed state rho(theta) = diag(0.5 + 0.4*cos(theta), 0.5 - 0.4*cos(theta)).
    # For fixed theta: R_y(+/- theta) |0><0| R_y(-/+ theta) averages to diag(cos^2(theta), sin^2(theta))!
    # Wait: R_y(theta)|0> = cos(theta)|0> + sin(theta)|1>, R_y(-theta)|0> = cos(theta)|0> - sin(theta)|1>.
    # Average of |psi_+><psi_+| and |psi_-><psi_-| is diag(cos^2(theta), sin^2(theta))!
    def site_chi_theta(theta, mixed=False):
        if not mixed:
            lam0 = 1.0
        else:
            lam0 = 0.5 + 0.4 * math.cos(theta)
        h_in = h2(lam0)
        c2 = math.cos(theta) ** 2
        s2 = math.sin(theta) ** 2
        out_p0 = lam0 * c2 + (1.0 - lam0) * s2
        return h2(out_p0) - h_in

    r_pure_exact, _ = quad(lambda th: site_chi_theta(th, False) * (2.0 / math.pi), 0.0, math.pi / 2.0)
    r_mix_exact, _ = quad(lambda th: site_chi_theta(th, True) * (2.0 / math.pi), 0.0, math.pi / 2.0)

    # Check empirical convergence of 1/N sum_k chi_k for continuous theta_k ~ Unif[0, pi/2]
    N_cont = 20000
    thetas = rng.uniform(0.0, math.pi / 2.0, size=N_cont)
    emp_pure = float(np.mean([site_chi_theta(th, False) for th in thetas]))
    emp_mix = float(np.mean([site_chi_theta(th, True) for th in thetas]))
    print(f"  [3B] Continuous site-type heterogeneous bath (theta ~ Unif[0, pi/2], N={N_cont}):")
    print(f"       r_pure: exact={r_pure_exact:.6f}, emp={emp_pure:.6f}")
    print(f"       r_mix : exact={r_mix_exact:.6f}, emp={emp_mix:.6f}")
    print(f"       ratio r_mix/r_pure = {r_mix_exact/r_pure_exact:.6f}")
    assert abs(emp_pure - r_pure_exact) < 5e-3
    assert abs(emp_mix - r_mix_exact) < 5e-3
    print("  CHECK 3 PASSED.\n")


def check_4_spectral_classification_mub_and_shifts():
    print("=" * 72)
    print("CHECK 4: Theorem 5 — Qubit Mrs. Gerber Dichotomy, Diagonal Phases/MUBs, Z_3 Shifts")
    print("=" * 72)
    rng = np.random.default_rng(1421104)

    # 4A. Qubit (d=2) Mrs. Gerber inequality: S(E(rho_h)) - h <= (1 - h/ln 2) S(E(rho_0))
    # Equality iff S(E(rho_0)) in {0, ln 2}
    max_excess_q = -1e9
    min_strict_gap = 1e9
    for _ in range(2500):
        K = int(rng.integers(2, 6))
        ws = rng.dirichlet(np.ones(K))
        Us = [haar_unitary(rng, 2) for _ in range(K)]
        lam0 = float(rng.uniform(0.05, 0.45))
        rho0 = np.diag([1.0, 0.0])
        rhoh = np.diag([lam0, 1.0 - lam0])
        h_val = h2(lam0)
        sig0 = sum(w * (mm(U, rho0, U.conj().T)) for w, U in zip(ws, Us))
        sigh = sum(w * (mm(U, rhoh, U.conj().T)) for w, U in zip(ws, Us))
        r0 = vn_entropy(sig0)
        rh = vn_entropy(sigh) - h_val
        rhs = (1.0 - h_val / math.log(2)) * r0
        max_excess_q = max(max_excess_q, rh - rhs)
        if 0.1 < r0 < math.log(2) - 0.1:
            min_strict_gap = min(min_strict_gap, rhs - rh)
    print(f"  [4A] Qubit Mrs. Gerber inequality across 2500 random mixed-unitary channels:")
    print(f"       max [r_h - (1 - h/ln2)*r_0] = {max_excess_q:.3e} (must be <= 0)")
    print(f"       min strict gap for interior 0.1 < r_0 < ln2-0.1: {min_strict_gap:.6e} (> 0)")
    assert max_excess_q <= 1e-12
    assert min_strict_gap > 1e-5

    # Explicit non-balanced single-type qubit failure at fixed delta:
    # Choose q_site so h2(q_site) = (1 - delta)*ln 2 (uniform prior => m_delta(0) = H/ln 2!)
    delta = 0.2
    q_site = brentq(lambda x: h2(x) - (1.0 - delta) * math.log(2), 1e-6, 0.5)
    lam_q = 0.25
    h_q = h2(lam_q)
    r0_nb = h2(q_site)
    rh_nb = h2(conv_bin(q_site, lam_q)) - h_q
    lin_q = 1.0 - h_q / math.log(2)
    print(f"       Single-type non-balanced qubit (delta={delta}, q_site={q_site:.5f}, lam0={lam_q}):")
    print(f"       r_h/r_0 = {rh_nb/r0_nb:.6f} < 1 - h/ln2 = {lin_q:.6f} (strict failure in d=2!)")
    assert rh_nb / r0_nb < lin_q - 1e-3

    # 4B. Random diagonal-phase unitaries in d=3: MUB (DFT) vs non-MUB real orthogonal W
    omega = np.exp(2j * math.pi / 3.0)
    W_dft = np.array([
        [1, 1, 1],
        [1, omega, omega ** 2],
        [1, omega ** 2, omega],
    ], dtype=complex) / math.sqrt(3.0)
    B_dft = np.abs(W_dft) ** 2
    assert np.allclose(B_dft, np.full((3, 3), 1.0 / 3.0), atol=1e-14)
    # Test 50 random diagonal spectra on MUB W_dft: all give exact 1 - h/ln 3
    max_mub_err = 0.0
    for _ in range(50):
        lam = rng.dirichlet(np.ones(3))
        out_spec = mm(B_dft, lam)
        ratio = (shannon_entropy(out_spec) - shannon_entropy(lam)) / math.log(3)
        max_mub_err = max(max_mub_err, abs(ratio - (1.0 - shannon_entropy(lam) / math.log(3))))
    print(f"  [4B] Random diagonal phases in d=3:")
    print(f"       MUB (DFT) max error over 50 random spectra = {max_mub_err:.3e}")
    assert max_mub_err < 1e-14

    # Non-MUB real orthogonal W with unbiased first column:
    W_nonmub = np.array([
        [1.0 / math.sqrt(3),  1.0 / math.sqrt(2),  1.0 / math.sqrt(6)],
        [1.0 / math.sqrt(3), -1.0 / math.sqrt(2),  1.0 / math.sqrt(6)],
        [1.0 / math.sqrt(3),  0.0,                -2.0 / math.sqrt(6)],
    ], dtype=float)
    assert np.allclose(mm(W_nonmub.T, W_nonmub), np.eye(3), atol=1e-14)
    B_nonmub = W_nonmub ** 2
    assert np.allclose(B_nonmub[:, 0], np.full(3, 1.0 / 3.0), atol=1e-14)
    lam_a = np.array([0.5, 0.25, 0.25])
    lam_b = np.array([0.25, 0.5, 0.25])
    h_ab = shannon_entropy(lam_a)
    assert abs(h_ab - shannon_entropy(lam_b)) < 1e-15
    spec_a = mm(B_nonmub, lam_a)  # (1/3, 1/3, 1/3)
    spec_b = mm(B_nonmub, lam_b)  # (3/8, 3/8, 1/4)
    ratio_a = (shannon_entropy(spec_a) - h_ab) / math.log(3)
    ratio_b = (shannon_entropy(spec_b) - h_ab) / math.log(3)
    lin_3 = 1.0 - h_ab / math.log(3)
    print(f"       Non-MUB orthogonal W: B*lam_a={spec_a}, ratio_a={ratio_a:.6f} (== 1-h/ln3={lin_3:.6f})")
    print(f"                             B*lam_b={spec_b}, ratio_b={ratio_b:.6f} (< 1-h/ln3!)")
    assert abs(ratio_a - lin_3) < 1e-14
    assert 0.0 < ratio_b < lin_3 - 1e-3

    # Verify non-commuting nature of random diagonal-phase unitaries in the {|e_i>} basis:
    # U(theta) = W^dag diag(e^{i theta}) W
    U1 = mm(W_nonmub.T, np.diag([1.0, -1.0, 1.0]), W_nonmub)
    U2 = mm(W_nonmub.T, np.diag([1.0, 1.0, -1.0]), W_nonmub)
    rho_a = np.diag(lam_a)
    rho_0_3 = np.diag([1.0, 0.0, 0.0])
    comm_norm_mix = np.linalg.norm(mm(U1, rho_a, U1.T, U2, rho_a, U2.T) -
                                   mm(U2, rho_a, U2.T, U1, rho_a, U1.T))
    comm_norm_pure = np.linalg.norm(mm(U1, rho_0_3, U1.T, U2, rho_0_3, U2.T) -
                                    mm(U2, rho_0_3, U2.T, U1, rho_0_3, U1.T))
    print(f"       Non-commutativity ||[tau_1, tau_2]||_F: mixed={comm_norm_mix:.6f}, pure={comm_norm_pure:.6f} > 0")
    assert comm_norm_mix > 0.02 and comm_norm_pure > 0.2

    # 4C. Shift-type unitaries on Z_3: non-uniform shift subspace-spreading super-linearity
    q_shift = np.array([0.5, 0.5, 0.0])
    lam_shift = np.array([0.5, 0.5, 0.0])
    conv3 = np.array([sum(q_shift[j] * lam_shift[(i - j) % 3] for j in range(3)) for i in range(3)])
    r0_z3 = shannon_entropy(q_shift)
    h_z3 = shannon_entropy(lam_shift)
    rh_z3 = shannon_entropy(conv3) - h_z3
    lin_z3 = 1.0 - h_z3 / math.log(3)
    print(f"  [4C] Shift-type Z_3 subspace-spreading (q=lam=(1/2,1/2,0)):")
    print(f"       q*lam = {conv3}, r_h/r_0 = {rh_z3/r0_z3:.6f} > 1 - h/ln3 = {lin_z3:.6f}")
    assert rh_z3 / r0_z3 > lin_z3 + 0.1
    print("  CHECK 4 PASSED.\n")


def check_5_deterministic_d2_hierarchical_counterexample():
    print("=" * 72)
    print("CHECK 5: Theorem 6 — Deterministic d_E = 2 Hierarchical Qubit Counterexample")
    print("=" * 72)

    # 5A. Exact algebraic verification on finite deterministic array K_L (L_U=2, L_V=2, b=2, N_L=384)
    LU, LV, b = 2, 2, 2
    gamma = 2.0 ** (-b)
    # Enumerate all k = (a, d, w1, c1, w2, c2) with a in F_2^{LU}\{0}
    sites = []
    for a in range(1, 1 << LU):
        for d_bit in range(2):
            for w1 in range(1 << LV):
                for c1 in range(2):
                    for w2 in range(1 << LV):
                        for c2 in range(2):
                            sites.append((a, d_bit, w1, c1, w2, c2))
    N_L = len(sites)
    assert N_L == ((1 << LU) - 1) * 2 * (1 << (b * (LV + 1))) == 384

    def dot2(x, y):
        return bin(x & y).count("1") & 1

    # Build full (N_L x D) bit matrix C[k, s] where s = (u << LV) | v
    D = 1 << (LU + LV)
    C = np.zeros((N_L, D), dtype=np.int8)
    E_mat = np.zeros((N_L, 1 << LV), dtype=np.int8)
    for k, (a, d_bit, w1, c1, w2, c2) in enumerate(sites):
        for v in range(1 << LV):
            ind1 = 1 if ((dot2(w1, v) ^ c1) == 0) else 0
            ind2 = 1 if ((dot2(w2, v) ^ c2) == 0) else 0
            e_val = ind1 & ind2
            E_mat[k, v] = e_val
            for u in range(1 << LU):
                r_val = dot2(a, u) ^ d_bit
                C[k, (u << LV) | v] = r_val ^ e_val

    # Check (i) Exact single-site balance on EVERY SINGLE SITE k = 0..N_L-1
    row_means = np.mean(C, axis=1)
    assert np.allclose(row_means, 0.5, atol=0.0), "Not all sites exactly balanced!"

    # Check (ii) Exact pairwise independence of E_mat across all distinct v != v'
    for v in range(1 << LV):
        assert abs(float(np.mean(E_mat[:, v])) - gamma) < 1e-15
        for vp in range(v + 1, 1 << LV):
            p11 = float(np.mean((E_mat[:, v] == 1) & (E_mat[:, vp] == 1)))
            assert abs(p11 - gamma * gamma) < 1e-15

    # Check (iii) Exact zero-overlap witness count >= 2*gamma*(1-gamma)*N_L for EVERY pair s != t
    min_witness = N_L
    for s in range(D):
        for t in range(s + 1, D):
            w_cnt = int(np.sum(C[:, s] != C[:, t]))
            min_witness = min(min_witness, w_cnt)
    expected_min = int(round(2.0 * gamma * (1.0 - gamma) * N_L))
    print(f"  [5A] Exact finite deterministic array (L_U={LU}, L_V={LV}, b={b}, N_L={N_L}, D={D}):")
    print(f"       All {N_L} sites have exact bar_tau_k = I/2 (max |mean - 0.5| = {np.max(np.abs(row_means-0.5)):.1e})")
    print(f"       Exact pairwise independence of e_k(v) verified for all {math.comb(1<<LV, 2)} pairs")
    print(f"       Min zero-overlap witness count across all {math.comb(D, 2)} pairs: {min_witness} == 2*gamma*(1-gamma)*N_L = {expected_min}")
    assert min_witness == expected_min

    # 5B. Analytic ratios & sharp delta* phase transition across b = 2, 3, 4, 6, 12
    print("  [5B] Analytic limiting ratios for b = 2, 3, 4, 6, 12 at q = 0.25 (1 - h/ln2 = 0.188722):")
    q = 0.25
    h_q = h2(q)
    lin = 1.0 - h_q / math.log(2)
    prev_ratio = lin
    for b_val in [2, 3, 4, 6, 12]:
        gam = 2.0 ** (-b_val)
        alp = 1.0 - h2(gam) / math.log(2)
        gq = conv_bin(gam, q)
        cU = 1.0 - h2(gq) / math.log(2)
        cV = (h2(gq) - h_q) / math.log(2)
        xU = alp / cU
        xV = (1.0 - alp) / cV
        d_star = 1.0 - xU * lin
        lim_rat = 1.0 / xV
        print(f"       b={b_val:2d} (gamma={gam:.6f}, alpha={alp:.5f}): "
              f"lim_ratio={lim_rat:.6f} ({100*(lim_rat/lin - 1):+6.2f}%), delta*={d_star:.5f}")
        assert lim_rat < prev_ratio
        prev_ratio = lim_rat
    assert prev_ratio < 0.06  # Demonstrates ratio -> 0 as b -> inf!

    # Check literal fixed-delta calibration (2-state-spiked uniform prior) at b=3, q=0.25, delta=0.05
    gam3 = 0.125
    alp3 = 1.0 - h2(gam3) / math.log(2)
    gq3 = conv_bin(gam3, q)
    cU3 = 1.0 - h2(gq3) / math.log(2)
    cV3 = (h2(gq3) - h_q) / math.log(2)
    delta_fix = 0.05
    x_fix_h = (1.0 - delta_fix - alp3) / cV3
    ratio_fix = (1.0 - delta_fix) / x_fix_h
    print(f"       Spiked-uniform fixed-delta calibration (b=3, q=0.25, delta={delta_fix}):")
    print(f"       R_delta(h)/R_delta(0) -> {ratio_fix:.6f} < 1 - h/ln2 = {lin:.6f}")
    assert ratio_fix < lin - 0.01

    # 5C. Direct finite-L Monte Carlo simulation of I(U, V : Y^m) at L=16 (D=65536, b=3, q=0.25)!
    # Computes exact conditional posterior entropies over all 2^{L_U} x 2^{L_V} states!
    rng = np.random.default_rng(1421105)
    L_tot = 16
    LU_sim = 7   # 7/16 = 0.4375 (close to alpha = 0.456436)
    LV_sim = 9   # 9/16 = 0.5625
    alp_eff = LU_sim / L_tot
    gam_sim = 0.125  # b = 3
    gq_sim = conv_bin(gam_sim, q)
    cU_sim = 1.0 - h2(gq_sim) / math.log(2)
    cV_sim = (h2(gq_sim) - h_q) / math.log(2)
    NU = 1 << LU_sim
    NV = 1 << LV_sim
    print(f"  [5C] Direct finite-L exact-posterior simulation (L={L_tot}, D={NU*NV}, L_U={LU_sim}, L_V={LV_sim}, b=3, q={q}):")

    def sim_curve_point(m, q_noise, n_trials=40):
        """Unbiased estimate of I(U,V : Y^m) / (L ln 2) using exact posterior over all 2^{L_U} x 2^{L_V} states."""
        I_tot_sum = 0.0
        for _ in range(n_trials):
            # Sample m i.i.d. sites: R[m, NU] ~ Bern(1/2), E[m, NV] ~ Bern(gamma)
            # (exact pairwise-independent marginal law for m i.i.d. sites from K_L)
            R = rng.integers(0, 2, size=(m, NU), dtype=np.int8)
            E = (rng.random((m, NV)) < gam_sim).astype(np.int8)
            # True transmitted state (u0=0, v0=0 by symmetry)
            c0 = R[:, 0] ^ E[:, 0]
            if q_noise == 0.0:
                y = c0
                # Exact I(U, V : Y^m) = L*ln2 - E[H(U, V | Y=y)]
                # Count how many (u, v) satisfy R[:, u] ^ E[:, v] == y, i.e., E[:, v] == y ^ R[:, u]
                # Pack bits into uint64 (since m <= 128, split into two uint64s if needed)
                # General vectorized exact match:
                # Match for each u: count of v with E[:, v] == (y ^ R[:, u])
                # Compute via hash of bytes for speed and exactness
                from collections import Counter
                e_bytes = [E[:, v].tobytes() for v in range(NV)]
                e_cnt = Counter(e_bytes)
                n_match = 0
                for u in range(NU):
                    target = (y ^ R[:, u]).tobytes()
                    n_match += e_cnt.get(target, 0)
                H_cond = math.log(n_match)
                I_tot_sum += (L_tot * math.log(2) - H_cond) / (L_tot * math.log(2))
            else:
                z = (rng.random(m) < q_noise).astype(np.int8)
                y = c0 ^ z
                llr = math.log(q_noise / (1.0 - q_noise))
                # For each u in 0..NU-1 and v in 0..NV-1, dist = Hamming(R[:,u]^y, E[:,v])
                # Represent bits as +/-1: dot = m - 2*dist => dist = (m - dot) / 2
                Ry_pm = (1 - 2 * (R ^ y[:, None])).astype(np.float32)  # (m, NU)
                E_pm = (1 - 2 * E).astype(np.float32)                 # (m, NV)
                dots = mm(Ry_pm.T, E_pm)                                 # (NU, NV)
                dists = 0.5 * (m - dots)
                logw = dists * llr                                    # (NU, NV)
                logw -= np.max(logw)
                w = np.exp(logw.astype(np.float64))
                p = w / np.sum(w)
                nz = p > 1e-300
                H_cond = float(-np.sum(p[nz] * np.log(p[nz])))
                I_tot_sum += (L_tot * math.log(2) - H_cond) / (L_tot * math.log(2))
        return I_tot_sum / n_trials

    # Test key x points: pure at x=0.5, 0.9, 1.25; mixed at x=2.0, 4.5 (near knee xU), 5.3 (linear prediction 1/lin!), 7.0 (near xV)
    for x_p in [0.5, 0.875, 1.25]:
        m_p = int(round(x_p * L_tot))
        val_p = sim_curve_point(m_p, 0.0, n_trials=60)
        theo_p = min(alp_eff, x_p * (1.0 - h2(gam_sim) / math.log(2))) + min(1.0 - alp_eff, x_p * h2(gam_sim) / math.log(2))
        print(f"       Pure  x={m_p/L_tot:5.3f} (m={m_p:3d}): sim={val_p:.4f}, theory={theo_p:.4f}")
    for x_m in [2.0, 4.0, 5.25, 6.5, 8.0]:
        m_m = int(round(x_m * L_tot))
        val_m = sim_curve_point(m_m, q, n_trials=40)
        theo_m = min(alp_eff, (m_m / L_tot) * cU_sim) + min(1.0 - alp_eff, (m_m / L_tot) * cV_sim)
        lin_pred = min(1.0, (m_m / L_tot) * lin)
        print(f"       Mixed x={m_m/L_tot:5.3f} (m={m_m:3d}): sim={val_m:.4f}, theory={theo_m:.4f} (naive linear={lin_pred:.4f})")
        # At x = 5.25 (right at naive linear saturation 1/lin = 5.299!), sim must be significantly below linear!
        if abs(x_m - 5.25) < 0.01:
            assert val_m < lin_pred - 0.05, f"Expected significant deficit below naive linear at x=5.25!"
            # Side-by-side negative control: pairwise-independent balanced qubit bath at the EXACT same L=16, m=84, q=0.25
            # By symmetry of i.i.d. uniform codewords, compute exact posterior over all D=2^16 states using fast block matrix!
            ctrl_sum = 0.0
            n_ctrl = 20
            llr = math.log(q / (1.0 - q))
            for _ in range(n_ctrl):
                # True codeword is all-0; other D-1 codewords have i.i.d. Binom(m, 1/2) Hamming distance to y!
                z_c = (rng.random(m_m) < q).astype(np.int8)
                d0 = int(np.sum(z_c))
                # Other D-1 codewords have independent distances ~ Binomial(m, 0.5) to y!
                d_other = rng.binomial(m_m, 0.5, size=NU * NV - 1)
                logw_c = np.empty(NU * NV, dtype=np.float64)
                logw_c[0] = d0 * llr
                logw_c[1:] = d_other * llr
                logw_c -= np.max(logw_c)
                w_c = np.exp(logw_c)
                p_c = w_c / np.sum(w_c)
                nz_c = p_c > 1e-300
                H_cond_c = float(-np.sum(p_c[nz_c] * np.log(p_c[nz_c])))
                ctrl_sum += (L_tot * math.log(2) - H_cond_c) / (L_tot * math.log(2))
            ctrl_val = ctrl_sum / n_ctrl
            print(f"       Control (i.i.d. balanced qubit, same L=16, m={m_m}, q={q}): sim={ctrl_val:.4f} > hierarchical={val_m:.4f} (gap={ctrl_val - val_m:+.4f})")
            assert ctrl_val > val_m + 0.06
    print("  CHECK 5 PASSED.\n")


def check_6_mixedness_enhanced_and_d3_phenomena():
    print("=" * 72)
    print("CHECK 6: Theorem 7 — d_E = 3 Mixedness-Enhanced Redundancy, Collapse & Cancellation")
    print("=" * 72)
    rng = np.random.default_rng(1421106)

    # 6A. Dark-subspace waking in d=3: Type 1 (frac 1-delta) Haar U(3), Type 2 (frac delta) 1 (+) U(2) fixing |e_0>
    delta = 0.2
    eps = 0.01
    lam_wake = np.array([0.0, 1.0 - eps, eps])
    h_wake = shannon_entropy(lam_wake)
    # Type 1: sigma_1(rho_0) = I/3, sigma_1(rho_h) = I/3
    # Type 2: sigma_2(rho_0) = |e_0><e_0| (chi=0), sigma_2(rho_h) = diag(0, 1/2, 1/2) (chi = ln 2 - h)
    r0 = (1.0 - delta) * math.log(3)
    rh = (1.0 - delta) * (math.log(3) - h_wake) + delta * (math.log(2) - h_wake)
    ratio_wake = rh / r0
    lin_wake = 1.0 - h_wake / math.log(3)
    ub_wake = lin_wake / (1.0 - delta)
    print(f"  [6A] Dark-subspace waking (d=3, delta={delta}, rho_h=diag(0, {1-eps}, {eps})):")
    print(f"       h = {h_wake:.6f}, 1 - h/ln3 = {lin_wake:.6f}")
    print(f"       Actual R_delta(h)/R_delta(0) = {ratio_wake:.6f} > 1.000000 (MIXED > PURE!)")
    print(f"       Universal fixed-delta ceiling 1/(1-delta)*(1-h/ln3) = {ub_wake:.6f}")
    assert ratio_wake > 1.05
    assert ratio_wake <= ub_wake + 1e-12

    # Direct finite-dimensional quantum Holevo verification showing chi(S:F_m; rho_h) > chi(S:F_m; rho_0)!
    # Use D_S = 16 uniform pointer states, m = 3 sites (2 of Type 1, 1 of Type 2 -> frac 1/3 Type 2)
    D_S = 16
    m = 3
    rho0_mat = np.diag([1.0, 0.0, 0.0])
    rhoh_mat = np.diag(lam_wake)
    chi0_list, chih_list = [], []
    for _ in range(30):
        # 2 sites of Type 1 (Haar U(3)), 1 site of Type 2 (1 (+) Haar U(2))
        U_site = []
        for k in range(m):
            if k < 2:
                U_site.append([haar_unitary(rng, 3) for _ in range(D_S)])
            else:
                cols = []
                for _ in range(D_S):
                    U = np.eye(3, dtype=complex)
                    U[1:, 1:] = haar_unitary(rng, 2)
                    cols.append(U)
                U_site.append(cols)
        dimF = 3 ** m
        bar0 = np.zeros((dimF, dimF), dtype=complex)
        barh = np.zeros((dimF, dimF), dtype=complex)
        for s in range(D_S):
            b0 = mm(U_site[0][s], rho0_mat, U_site[0][s].conj().T)
            bh = mm(U_site[0][s], rhoh_mat, U_site[0][s].conj().T)
            for k in range(1, m):
                b0 = np.kron(b0, mm(U_site[k][s], rho0_mat, U_site[k][s].conj().T))
                bh = np.kron(bh, mm(U_site[k][s], rhoh_mat, U_site[k][s].conj().T))
            bar0 += b0 / D_S
            barh += bh / D_S
        chi0_list.append(vn_entropy(bar0))
        chih_list.append(vn_entropy(barh) - m * h_wake)
    mean_chi0 = float(np.mean(chi0_list))
    mean_chih = float(np.mean(chih_list))
    print(f"       Direct finite-dim quantum verification (D=16, m=3, 30 trials):")
    print(f"       E[chi(S:F_3; rho_h)] = {mean_chih:.5f} > E[chi(S:F_3; rho_0)] = {mean_chi0:.5f}")
    assert mean_chih > mean_chi0 + 0.1

    # 6B. Complete redundancy collapse R_delta(h) = 0 for h = ln 2 < ln 3 at fixed delta >= 1 - ln2/ln3
    delta_col = 1.0 - math.log(2) / math.log(3)  # ~0.36907
    # Single-type U(2) (+) 1 acting on span{|e_0>, |e_1>}, fixing |e_2>, uniform prior:
    # Pure rate r0 = ln 2 = (1 - delta_col)*ln 3 => m_{delta_col}(0) = H/ln 3!
    # Mixed rho_h = diag(1/2, 1/2, 0) (h = ln 2 < ln 3): U rho_h U^dag = rho_h => r_h = 0!
    lam_col = np.array([0.5, 0.5, 0.0])
    h_col = shannon_entropy(lam_col)
    U_test = np.eye(3, dtype=complex)
    U_test[:2, :2] = haar_unitary(rng, 2)
    diff_col = np.linalg.norm(mm(U_test, np.diag(lam_col), U_test.conj().T) - np.diag(lam_col))
    print(f"  [6B] Zero-redundancy collapse (d=3, delta={delta_col:.5f}, h=ln 2 < ln 3):")
    print(f"       ||U rho_h U^dag - rho_h|| = {diff_col:.2e} => r_h = 0 identically (R_delta(h) = 0)")
    assert diff_col < 1e-14

    # 6C. Cross-type cancellation at fixed delta: r_h = (1 - h/ln 3)*r_0 while NO site type has sigma_j(rho_h) = I/3
    # Type 1 (weight alpha_1): non-MUB diagonal-phase channel W_nonmub with lam' = (1/4, 1/2, 1/4) -> r_{1,0} = ln 3, r_{1,h} < ln 3 - h
    # Type 2 (weight 1 - alpha_1): dark-waking 1 (+) U(2) -> r_{2,0} = 0, r_{2,h} = S(diag(1/4, 3/8, 3/8)) - h > 0!
    lam_c = np.array([0.25, 0.5, 0.25])
    h_c = shannon_entropy(lam_c)
    # Type 1: B_nonmub * lam_c = (3/8, 3/8, 1/4)
    r1_0 = math.log(3)
    r1_h = shannon_entropy([3.0 / 8.0, 3.0 / 8.0, 0.25]) - h_c
    # Type 2: sigma_2(lam_c) = (1/4, 3/8, 3/8) -> SAME entropy, r2_0 = 0, r2_h = r1_h > 0!
    r2_0 = 0.0
    r2_h = shannon_entropy([0.25, 3.0 / 8.0, 3.0 / 8.0]) - h_c
    # Solve alpha_1 * r1_h + (1 - alpha_1) * r2_h = (1 - h_c/ln 3) * (alpha_1 * r1_0)
    # Wait: here r1_h = r2_h, so alpha_1 = r2_h / (ln 3 - h_c) in (0, 1)!
    alpha_1 = r2_h / (math.log(3) - h_c)
    assert 0.0 < alpha_1 < 1.0
    r0_tot = alpha_1 * r1_0 + (1.0 - alpha_1) * r2_0
    rh_tot = alpha_1 * r1_h + (1.0 - alpha_1) * r2_h
    print(f"  [6C] Cross-type cancellation (d=3, delta={1-alpha_1:.5f}, alpha_1={alpha_1:.5f}):")
    print(f"       Type 1 sigma_1(rho_h) = (3/8,3/8,1/4) != I/3; Type 2 sigma_2(rho_h) = (1/4,3/8,3/8) != I/3")
    print(f"       Yet r_h/r_0 = {rh_tot/r0_tot:.6f} == 1 - h/ln3 = {1 - h_c/math.log(3):.6f} EXACTLY!")
    assert abs(rh_tot / r0_tot - (1.0 - h_c / math.log(3))) < 1e-14
    print("  CHECK 6 PASSED.\n")


def main():
    check_1_exact_identity_and_universal_bounds()
    check_2_decoherence_and_infinite_dim_pointer()
    check_3_continuous_site_types_and_binary_test()
    check_4_spectral_classification_mub_and_shifts()
    check_5_deterministic_d2_hierarchical_counterexample()
    check_6_mixedness_enhanced_and_d3_phenomena()
    print("=" * 72)
    print("ALL CHECKS PASSED")
    print("=" * 72)


if __name__ == "__main__":
    main()
