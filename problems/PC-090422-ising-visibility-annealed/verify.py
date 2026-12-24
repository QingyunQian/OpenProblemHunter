#!/usr/bin/env python3
"""Exact finite-torus, algebraic, and high-precision variational checks for
PC-90422 (annealed visibility exponent, integer-moment spectrum, and
quenched-annealed phase diagram of the ordered 2D Ising torus).

All tests are exact finite enumerations, algebraic identity checks, or
high-precision Decimal (150-digit) numerical checks of the elementary inequalities in proof.md.
None are extrapolated to claim a thermodynamic limit.
"""

from __future__ import annotations

import itertools
import math
from decimal import Decimal, getcontext
import numpy as np
from scipy import optimize

getcontext().prec = 150


def ising_exact_torus_L3(K: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (spins [512,9], P_plus [512], P_minus [512]) on the odd 3x3 torus."""
    L = 3
    n = L * L
    edges = []
    for r in range(L):
        for c in range(L):
            u = r * L + c
            edges.append((u, r * L + (c + 1) % L))
            edges.append((u, ((r + 1) % L) * L + c))
    assert len(edges) == 18

    bits = np.arange(1 << n, dtype=np.int64)
    spins = np.empty((1 << n, n), dtype=np.int8)
    for i in range(n):
        spins[:, i] = np.where((bits >> i) & 1, 1, -1)

    bond_sum = np.zeros(1 << n, dtype=np.int64)
    for u, v in edges:
        bond_sum += spins[:, u].astype(np.int64) * spins[:, v].astype(np.int64)

    # Shift bond_sum for numerical stability.
    weights = np.exp(K * (bond_sum - bond_sum.max()))
    mag = spins.sum(axis=1)
    assert np.all(mag != 0)
    Z_plus = weights[mag > 0].sum()
    Z_minus = weights[mag < 0].sum()
    assert abs(Z_plus - Z_minus) / Z_plus < 1e-14
    P_plus = np.where(mag > 0, weights / Z_plus, 0.0)
    P_minus = np.where(mag < 0, weights / Z_minus, 0.0)
    return spins, P_plus, P_minus


def visibility_for_subset(
    spins: np.ndarray,
    P_plus: np.ndarray,
    P_minus: np.ndarray,
    subset: tuple[int, ...],
    theta: float = 0.5,
    channel: np.ndarray | None = None,
) -> float:
    """Compute sum_y P_+^E(y)^theta P_-^E(y)^(1-theta)."""
    k = len(subset)
    idx = np.zeros(spins.shape[0], dtype=np.int64)
    for pos, site in enumerate(subset):
        idx |= ((spins[:, site] > 0).astype(np.int64) << pos)
    num_pat = 1 << k
    mp = np.bincount(idx, weights=P_plus, minlength=num_pat)
    mm = np.bincount(idx, weights=P_minus, minlength=num_pat)
    if channel is not None:
        # channel[s_bit, y_bit], s_bit=0 -> -1, s_bit=1 -> +1
        M = channel.shape[1]
        # Tensor transform site by site.
        tp = mp.reshape((2,) * k)
        tm = mm.reshape((2,) * k)
        for axis in range(k):
            tp = np.tensordot(tp, channel, axes=([0], [0]))
            tm = np.tensordot(tm, channel, axes=([0], [0]))
        mp = tp.reshape(-1)
        mm = tm.reshape(-1)
        mask = (mp > 0) & (mm > 0)
        return float(np.sum((mp[mask] ** theta) * (mm[mask] ** (1.0 - theta))))
    mask = (mp > 0) & (mm > 0)
    return float(np.sum((mp[mask] ** theta) * (mm[mask] ** (1.0 - theta))))


def dec_sinh(x: Decimal) -> Decimal:
    return (x.exp() - (-x).exp()) / Decimal(2)


def dec_tanh(x: Decimal) -> Decimal:
    ep = x.exp()
    em = (-x).exp()
    return (ep - em) / (ep + em)


def ising_params_dec(K: Decimal) -> tuple[Decimal, Decimal, Decimal]:
    """Return (m_*, kappa_K, tau_K) to ~45 decimal digits."""
    sh = dec_sinh(Decimal(2) * K)
    m8 = Decimal(1) - Decimal(1) / (sh ** 4)
    m = m8 ** (Decimal(1) / Decimal(8))
    kappa = -Decimal("0.5") * (Decimal(1) - m * m).ln()
    tau = Decimal(2) * K + dec_tanh(K).ln()
    return m, kappa, tau


def ising_params_float(K: float) -> tuple[float, float, float]:
    m, kappa, tau = ising_params_dec(Decimal(str(K)))
    return float(m), float(kappa), float(tau)


def solve_K_for_p_kappa(p: int, target: Decimal = Decimal(2).ln()) -> Decimal:
    """Solve p * kappa_K = target by bisection in 50-digit Decimal."""
    Kc = Decimal("0.5") * (Decimal(1) + Decimal(2).sqrt()).ln()
    lo = Kc + Decimal("1e-12")
    hi = Decimal("2.0")
    for _ in range(160):
        mid = (lo + hi) / Decimal(2)
        _, kap, _ = ising_params_dec(mid)
        if Decimal(p) * kap < target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / Decimal(2)


def test_L3_exact() -> None:
    print("=== 1. EXACT 3x3 TORUS ENUMERATION ===")
    K_ref = 0.5 * math.log(3.0)
    spins, Pp, Pm = ising_exact_torus_L3(K_ref)
    v_nbr = visibility_for_subset(spins, Pp, Pm, (0, 1))
    v_opp = visibility_for_subset(spins, Pp, Pm, (0, 4))
    assert abs(v_nbr - 0.165967) < 1e-6, f"Unexpected v_nbr={v_nbr}"
    assert abs(v_opp - 0.111507) < 1e-6, f"Unexpected v_opp={v_opp}"
    print(f"L=3, K=(log 3)/2 ref match: neighbors={v_nbr:.6f}, opp_corners={v_opp:.6f}")

    for K in (K_ref, 1.0, 1.5):
        spins, Pp, Pm = ising_exact_torus_L3(K)
        for k in (1, 2, 3, 4):
            subsets = list(itertools.combinations(range(9), k))
            vals = np.array([visibility_for_subset(spins, Pp, Pm, s) for s in subsets])
            e1, e2, e3 = vals.mean(), (vals ** 2).mean(), (vals ** 3).mean()
            e_log = -np.log(vals).mean() / 3.0
            ann_rate = -math.log(e1) / 3.0
            var_ratio = (e2 - e1 * e1) / (e1 * e1)
            assert ann_rate <= e_log + 1e-14
            assert e2 >= e1 * e1 - 1e-15
            assert var_ratio >= -1e-15
            if k in (2, 4):
                print(
                    f"  K={K:.4f}, |E|={k}: E[V]={e1:.6f}, E[V^2]={e2:.6f}, E[V^3]={e3:.6f}, "
                    f"Var/E^2={var_ratio:.6f}, -log(E[V])/3={ann_rate:.6f} <= E[-log V]/3={e_log:.6f}"
                )

    # Check Theorem 1b asymmetric channel + tilted overlap + Holder + Maclaurin on L=3.
    spins, Pp, Pm = ising_exact_torus_L3(1.0)
    theta = 0.3
    W = np.array([[0.8, 0.2], [0.1, 0.9]])  # row 0: s=-1, row 1: s=+1
    m_star, _, _ = ising_params_float(1.0)
    p_plus = 0.5 * (1.0 - m_star) * W[0] + 0.5 * (1.0 + m_star) * W[1]
    p_minus = 0.5 * (1.0 + m_star) * W[0] + 0.5 * (1.0 - m_star) * W[1]
    c_pm = -math.log(np.sum((p_plus ** theta) * (p_minus ** (1.0 - theta))))
    c_mp = -math.log(np.sum((p_minus ** theta) * (p_plus ** (1.0 - theta))))
    assert abs(c_pm - c_mp) > 1e-3, "Channel should be asymmetric at theta=0.3"
    # Verify exact affine representation phi(s) = sum_y W(y|s) (p_minus(y)/p_plus(y))^(1-theta)
    phi_m = np.sum(W[0] * (p_minus / p_plus) ** (1.0 - theta))
    phi_p = np.sum(W[1] * (p_minus / p_plus) ** (1.0 - theta))
    alpha_c = 0.5 * (phi_p + phi_m)
    beta_c = 0.5 * (phi_p - phi_m)
    assert abs(alpha_c + beta_c * m_star - math.exp(-c_pm)) < 1e-14
    assert abs(alpha_c - beta_c - phi_m) < 1e-14
    assert abs(alpha_c + beta_c - phi_p) < 1e-14

    # Verify exact Holder + p-replica bound for p=1,2 on L=3 with k=2.
    subsets = list(itertools.combinations(range(9), 2))
    v_tilted = np.array([
        visibility_for_subset(spins, Pp, Pm, s, theta=theta, channel=W)
        for s in subsets
    ])
    ratio = (p_minus / p_plus) ** (1.0 - theta)
    ratio_inv = (p_plus / p_minus) ** theta
    phi_site_1 = np.array([phi_m, phi_p])  # index 0: s=-1, index 1: s=+1
    psi_m = np.sum(W[0] * ratio_inv)
    psi_p = np.sum(W[1] * ratio_inv)
    psi_site_1 = np.array([psi_m, psi_p])
    for p in (1, 2):
        lhs = float(np.mean(v_tilted ** p))
        # Exact site factor per config for p-replica expansion
        f_plus = np.empty(len(subsets))
        f_minus = np.empty(len(subsets))
        s_bits = (spins > 0).astype(np.int64)
        phi_cfg = phi_site_1[s_bits]  # [512, 9]
        psi_cfg = psi_site_1[s_bits]
        for idx_s, sub in enumerate(subsets):
            val_p = float(np.sum(Pp * np.prod(phi_cfg[:, list(sub)], axis=1)))
            val_m = float(np.sum(Pm * np.prod(psi_cfg[:, list(sub)], axis=1)))
            f_plus[idx_s] = val_p ** p
            f_minus[idx_s] = val_m ** p
        rhs = (np.mean(f_plus) ** theta) * (np.mean(f_minus) ** (1.0 - theta))
        assert lhs <= rhs + 1e-14, f"Holder failed: {lhs} > {rhs}"
        # Check Maclaurin inequality on the p-replica product average over E.
        rng = np.random.default_rng(42)
        picks = rng.choice(np.where(Pp > 0)[0], size=(20, p), replace=True)
        for tup in picks:
            prod_i = np.prod(phi_cfg[tup, :], axis=0)  # length 9
            mac_lhs = float(np.mean([prod_i[sub[0]] * prod_i[sub[1]] for sub in subsets]))
            mac_rhs = float(np.mean(prod_i) ** 2)
            assert mac_lhs <= mac_rhs + 1e-14
    print(
        f"  Theorem 1b asymmetric channel (theta={theta}): c(+,-)={c_pm:.6f}, c(-,+)={c_mp:.6f}; "
        "affine identity, p=1,2 Holder, and Maclaurin all PASS."
    )


def test_algebraic_identities() -> None:
    print("\n=== 2. ALGEBRAIC IDENTITIES (THEOREM 1 & 1b) ===")
    # 1. Binomial identity in 50-digit Decimal (avoids float64 underflow at K=5.0)
    max_err = Decimal(0)
    for Ks in ("0.45", "0.5", "0.7", "1.0", "2.0", "5.0"):
        m_d, kappa_d, _ = ising_params_dec(Decimal(Ks))
        om2 = Decimal(1) - m_d * m_d
        for d in range(7):
            s = sum(((-m_d * m_d) ** len(T)) for r in range(d + 1) for T in itertools.combinations(range(d), r))
            lhs = (om2 ** (-Decimal(d) / Decimal(2))) * s
            rhs = (-Decimal(d) * kappa_d).exp()
            rel = abs(lhs - rhs) / rhs
            if rel > max_err:
                max_err = rel
    assert max_err < Decimal("1e-40"), f"Binomial rel err={max_err}"
    print(f"  Binomial identity max rel error (150-digit Decimal, d=0..6, 6 K values): {float(max_err):.2e}")

    # 2. Exact 3-class Gibbs/KL variational identity
    rng = np.random.default_rng(12345)
    max_kl_err = 0.0
    for _ in range(20):
        alpha = rng.dirichlet([1.5, 1.5, 1.5])
        p = int(rng.integers(1, 5))
        c_pm, c_mp = rng.uniform(0.1, 3.0, size=2)
        target = -math.log(alpha[0] + alpha[1] * math.exp(-p * c_pm) + alpha[2] * math.exp(-p * c_mp))
        q_opt = np.array([alpha[0], alpha[1] * math.exp(-p * c_pm), alpha[2] * math.exp(-p * c_mp)])
        q_opt /= q_opt.sum()
        val_opt = float(np.sum(q_opt * np.log(q_opt / alpha)) + p * (q_opt[1] * c_pm + q_opt[2] * c_mp))
        max_kl_err = max(max_kl_err, abs(val_opt - target))
        # Check random competitors strictly >= target
        qs = rng.dirichlet([1.0, 1.0, 1.0], size=200)
        vals = np.sum(qs * np.log(qs / alpha), axis=1) + p * (qs[:, 1] * c_pm + qs[:, 2] * c_mp)
        assert np.all(vals >= target - 1e-13)
    assert max_kl_err < 1e-13
    print(f"  3-class KL/Gibbs variational identity max err: {max_kl_err:.2e} (20x200 competitors OK)")

    # 3. Generalized Holder decoupling on random cell profiles
    max_h_gap = 0.0
    for _ in range(30):
        M = 50
        w = rng.dirichlet(np.ones(M))
        p = int(rng.integers(2, 6))
        c_pm, c_mp = rng.uniform(0.2, 2.5, size=2)
        vals = np.array([1.0, math.exp(-c_pm), math.exp(-c_mp)])
        idx = rng.integers(0, 3, size=(p, M))
        h = vals[idx]
        lhs = float(np.sum(w * np.prod(h, axis=0)))
        rhs = float(np.prod([np.sum(w * (h[ell] ** p)) ** (1.0 / p) for ell in range(p)]))
        assert lhs <= rhs + 1e-14
        max_h_gap = max(max_h_gap, rhs - lhs)
    print(f"  Generalized Holder decoupling verified (30 trials, max nonnegative gap={max_h_gap:.4f})")

    # 4. Exact affine/Lipschitz & telescoping check for Theorem 1 Step 9 (150-digit Decimal)
    for Ks in ("0.45", "0.8", "1.5"):
        m_d, kappa_d, _ = ising_params_dec(Decimal(Ks))
        for p in (1, 2, 3):
            lhs = (Decimal(p) * kappa_d).exp() * (((Decimal(1) + m_d) / (Decimal(1) - m_d)) ** (Decimal(p) / Decimal(2)))
            rhs = (Decimal(1) - m_d) ** (-Decimal(p))
            assert abs(lhs - rhs) / rhs < Decimal("1e-100")
    print("  Step 9 constant identity e^{p kappa} ((1+m)/(1-m))^{p/2} = (1-m)^{-p}: PASS (rel err < 1e-100)")

    # 5. Low-T dual bound xi(e_1) = tau_K >= 2K - log 3 for K > (log 3)/2
    for K in (0.55, 0.6, 1.0, 2.0, 5.0, 10.0):
        _, _, tau = ising_params_float(K)
        tau_tilde = 2.0 * K - math.log(3.0)
        assert tau >= tau_tilde > 0.0
    print(f"  tau_K >= 2K - log 3 verified for K in [0.55, 10.0] (K_min_dual={0.5*math.log(3):.6f})")


def test_theorem2_phase_diagram() -> None:
    print("\n=== 3. THEOREM 2 PHASE DIAGRAM (150-DIGIT DECIMAL + GRID CHECKS) ===")
    Kc = Decimal("0.5") * (Decimal(1) + Decimal(2).sqrt()).ln()
    K_3br_1 = solve_K_for_p_kappa(1, Decimal(2).ln())
    K_3br_2 = solve_K_for_p_kappa(2, Decimal(2).ln())
    # Closed-form check: kappa_K = log 2 => 1 - m^2 = 1/4 => m^2 = 3/4 => sinh(2K) = (256/175)^(1/4)
    K_3br_1_exact = Decimal("0.5") * ((Decimal(256) / Decimal(175)) ** Decimal("0.25") + (Decimal(1) + (Decimal(256) / Decimal(175)) ** Decimal("0.5")).sqrt()).ln()
    assert abs(K_3br_1 - K_3br_1_exact) < Decimal("1e-40")
    print(f"  K_c                = {Kc:.12f}")
    print(f"  K_3br (p=1, k=ln2) = {K_3br_1:.12f} (closed form match err={abs(K_3br_1-K_3br_1_exact):.2e})")
    print(f"  K_3br (p=2, 2k=ln2)= {K_3br_2:.12f}")

    # Compute C_0 = sup_{s>0} log(1+s)/sqrt(s)
    res_c0 = optimize.minimize_scalar(lambda s: -math.log(1.0 + s) / math.sqrt(s), bounds=(0.1, 20.0), method="bounded")
    C0 = -res_c0.fun
    s_star = res_c0.x
    print(f"  C_0 = sup log(1+s)/sqrt(s) = {C0:.10f} at s* = {s_star:.8f}")

    # Threshold ordering and universal gap table
    print("  Thresholds (K, p): a_0 < a* < a_1, and gap at a*:")
    for Kf in (0.45, 0.47, float(K_3br_1), 0.6, 1.0, 2.0, 5.0, 10.0):
        K = Decimal(str(Kf))
        m, kap, tau = ising_params_dec(K)
        a_star = Decimal(2) * tau / kap
        for p in (1, 2):
            pk = Decimal(p) * kap
            a0 = Decimal(p) * tau / (((Decimal(1) + pk.exp()) / Decimal(2)).ln())
            a1 = Decimal(p) * tau / ((Decimal(2) / (Decimal(1) + (-pk).exp())).ln())
            assert Decimal(0) < a0 < a_star < a1
            # Half-stripe value at a*
            hs_at_astar = Decimal(p) * tau + a_star * ((Decimal(2) / (Decimal(1) + (-pk).exp())).ln())
            assert hs_at_astar < Decimal(2 * p) * tau
            a_minus_1 = Decimal(2 * p) * tau / (pk.exp() - Decimal(1))
            a_minus_2 = Decimal(str(math.sqrt(2.0) / C0)) * Decimal(p) * tau / ((pk.exp() - Decimal(1)).sqrt())
            a_minus = max(a_minus_1, a_minus_2)
            assert a_minus > Decimal(0)
            if p == 1 or Kf in (0.45, 1.0, 5.0):
                print(
                    f"    K={Kf:7.4f} p={p}: m={float(m):.4f} kap={float(kap):.4f} tau={float(tau):.4f} | "
                    f"a-={float(a_minus):.5f}, a0={float(a0):.5f}, a*={float(a_star):.5f}, a1={float(a1):.5f} | "
                    f"hs(a*)/(2p*tau)={float(hs_at_astar/(Decimal(2*p)*tau)):.6f}"
                )

    # Check non-self-averaging window [a_1^(1)(K), a_1^(2)(K))
    for Kf in (0.46, 0.7, 1.5, 5.0):
        K = Decimal(str(Kf))
        _, kap, tau = ising_params_dec(K)
        a1_1 = tau / ((Decimal(2) / (Decimal(1) + (-kap).exp())).ln())
        a1_2 = Decimal(2) * tau / ((Decimal(2) / (Decimal(1) + (-Decimal(2) * kap).exp())).ln())
        assert a1_2 > a1_1
        a_mid = (a1_1 + a1_2) / Decimal(2)
        lam1 = Decimal(2) * tau  # exact by Theorem 2 Part 1
        lam2_ub = Decimal(2) * tau + a_mid * ((Decimal(2) / (Decimal(1) + (-Decimal(2) * kap).exp())).ln())
        assert lam2_ub < Decimal(2) * lam1
        print(
            f"  Non-self-averaging K={Kf}: [a1^(1), a1^(2)) = [{float(a1_1):.4f}, {float(a1_2):.4f}), "
            f"at mid a={float(a_mid):.4f}: 2*Lam(1)-Lam(2) >= {float(Decimal(2)*lam1 - lam2_ub):.6f} > 0"
        )

    # Verify elementary inequalities in Theorem 2 Parts 1 & 4 on fine grids
    u = np.linspace(0.0, 0.5, 401)
    v = np.linspace(0.0, 0.5, 401)
    U, V = np.meshgrid(u, v, indexing="ij")
    T = U + V

    # Part 1: sqrt(2u)+sqrt(2v)-1 >= sqrt(2t-1) for t >= 1/2
    mask_hi = T >= 0.5
    diff1 = np.sqrt(2.0 * U[mask_hi]) + np.sqrt(2.0 * V[mask_hi]) - 1.0 - np.sqrt(np.maximum(0.0, 2.0 * T[mask_hi] - 1.0))
    assert diff1.min() >= -1e-15

    # Part 1: x^(-1/2) log(1+cx) nondecreasing on (0,1] for c in (0,1]
    xs = np.linspace(1e-6, 1.0, 500)
    for c in (0.01, 0.1, 0.3, 0.5, 0.9, 1.0):
        vals = np.log(1.0 + c * xs) / np.sqrt(xs)
        assert np.all(np.diff(vals) >= -1e-12)
        # Also verify f_p(u,v) >= 2p*tau at a = a_1^(p) using sqrt(2u)+sqrt(2v) lower bound
        t_lo = T[~mask_hi]
        arg_lo = 1.0 - c * (1.0 - 2.0 * t_lo)
        pos = arg_lo > 0.0
        f_lo = np.sqrt(2.0 * t_lo[pos]) - 1.0 - np.log(arg_lo[pos]) / math.log(1.0 + c)
        assert f_lo.min() >= -1e-14
        x_hi = 2.0 * T[mask_hi] - 1.0
        f_hi = np.sqrt(np.maximum(0.0, x_hi)) - np.log(1.0 + c * x_hi) / math.log(1.0 + c)
        assert f_hi.min() >= -1e-14

    # Part 4: g(u) = sqrt(2u)-2u >= 2u(1/2-u), concavity bound for d in (0, 1/2], and 2D check
    g_diff = (np.sqrt(2.0 * u) - 2.0 * u) - 2.0 * u * (0.5 - u)
    assert g_diff.min() >= -1e-15
    zs = np.linspace(0.0, 1.0, 1001)
    for d in (0.001, 0.05, 0.2, 0.35, 0.5):
        h_z = zs + d * zs * (1.0 - zs) - np.log(1.0 + d * zs) / math.log(1.0 + d)
        assert h_z.min() >= -1e-14
        # Check second derivative bound d/log(1+d) <= 3/2 < 2
        assert d / math.log(1.0 + d) <= 1.5 + 1e-12
    # Check 2(u+v)(1-2u-2v) <= 4[u(1/2-u)+v(1/2-v)] on t <= 1/2
    rem_diff = 4.0 * (U[~mask_hi] * (0.5 - U[~mask_hi]) + V[~mask_hi] * (0.5 - V[~mask_hi])) - 2.0 * T[~mask_hi] * (1.0 - 2.0 * T[~mask_hi])
    assert rem_diff.min() >= -1e-15
    # Verify exact 3-branch lower bound at K = 0.46, 0.47, K_3br_1 for p=1
    for Kf in (0.46, 0.47, float(K_3br_1)):
        _, kap, tau = ising_params_float(Kf)
        assert kap <= math.log(2.0) + 1e-12
        a0 = tau / math.log((1.0 + math.exp(kap)) / 2.0)
        a1 = tau / math.log(2.0 / (1.0 + math.exp(-kap)))
        for a in (0.5 * a0, a0, 0.5 * (a0 + a1), a1, 1.5 * a1):
            exact_3br = min(a * kap, tau + a * math.log(2.0 / (1.0 + math.exp(-kap))), 2.0 * tau)
            F_lb = tau * (np.sqrt(2.0 * U) + np.sqrt(2.0 * V)) - a * np.log(T + (1.0 - T) * math.exp(-kap))
            assert F_lb.min() >= exact_3br - 1e-12, f"3br fail K={Kf} a={a}: {F_lb.min()} < {exact_3br}"
    print("  Theorem 2 Parts 1 & 4 elementary inequalities and 401x401 grid checks: ALL PASS")

    # Part 5: Low-T Wulff droplet dominance and high-p logarithmic multifractal scaling
    print("  Theorem 2 Part 5 (low-T droplet & high-p multifractal checks):")
    for Kf, a in ((10.0, 0.5), (10.0, 1.0), (20.0, 1.0)):
        _, kap, tau = ising_params_float(Kf)
        tau_tilde = 2.0 * Kf - math.log(3.0)
        pure = a * kap
        coex = 2.0 * tau
        hs = tau + a * math.log(2.0 / (1.0 + math.exp(-kap)))
        drop_ub = 2.0 * a * (1.0 + math.log(tau / a))
        drop_lb_1 = 2.0 * a * (1.0 + math.log(tau_tilde / a)) - a * math.exp(-0.5 * kap)
        drop_lb_2 = 0.5 * a * kap - a * math.log(2.0)
        drop_lb_3 = tau_tilde - a * math.log(2.0)
        lb = min(drop_lb_1, drop_lb_2, drop_lb_3)
        assert lb <= drop_ub < min(pure, hs, coex)
        print(
            f"    K={Kf:4.1f}, a={a:.1f}: pure={pure:.2f}, hs={hs:.2f}, coex={coex:.2f}, "
            f"droplet in [{lb:.4f}, {drop_ub:.4f}], ratio I_ann/I_q <= {drop_ub/min(pure,coex):.4f}"
        )

    # High-p scaling at K=1.0, a=1.0
    _, kap, tau = ising_params_float(1.0)
    tau_tilde = 2.0 * 1.0 - math.log(3.0)
    for p in (10, 50, 200, 1000):
        ub = 2.0 * a * (1.0 + math.log(p * tau / a))
        lb1 = 2.0 * a * (1.0 + math.log(p * tau_tilde / a)) - a * math.exp(-0.5 * p * kap)
        lb2 = 0.5 * p * a * kap - a * math.log(2.0)
        lb3 = p * tau_tilde - a * math.log(2.0)
        lb = min(lb1, lb2, lb3)
        assert lb <= ub
        print(
            f"    K=1.0, a=1.0, p={p:4d}: Lam(p) in [{lb:.4f}, {ub:.4f}], "
            f"Lam(p)/(2a log p) in [{lb/(2*a*math.log(p)):.3f}, {ub/(2*a*math.log(p)):.3f}]"
        )

    # Check K=10, a=10 single half-stripe dominance over pure, droplet, and coexistence
    _, kap10, tau10 = ising_params_float(10.0)
    a_hs = 10.0
    hs10 = tau10 + a_hs * math.log(2.0 / (1.0 + math.exp(-kap10)))
    drop10_lb = 2.0 * 10.0 * (1.0 + math.log((20.0 - math.log(3.0)) / 10.0)) - 10.0 * math.exp(-0.5 * kap10)
    assert hs10 < min(a_hs * kap10, 2.0 * tau10, drop10_lb)
    print(f"    K=10.0, a=10.0 (half-stripe regime): hs={hs10:.4f} < droplet_lb={drop10_lb:.4f} < coex={2*tau10:.4f}")


def test_corollary_lower_tail() -> None:
    print("\n=== 4. COROLLARY (SMALL-r LOWER-TAIL RATE ASYMPTOTIC) ===")
    K = 1.0
    a = 1.0
    _, kap, tau = ising_params_float(K)
    # Using exact lower bound with w_lb = sqrt(8)*tau and upper bound with w_ub = 4*tau
    w_lb = math.sqrt(8.0) * tau
    w_ub = 4.0 * tau
    for r in (0.1, 0.02, 0.005, 0.001):
        p = math.ceil(2.0 * a / r)
        # Rigorous lower bound on Lambda_K(p) - p*r using I_K(u) >= min(w_lb sqrt(u), 2 tau)
        lb1 = 2.0 * a * (1.0 + math.log(p * w_lb / (4.0 * a))) - a * math.exp(-0.5 * p * kap) - p * r
        lb2 = 0.5 * p * a * kap - a * math.log(2.0) - p * r
        lb3 = p * tau - p * r
        lb = min(lb1, lb2, lb3)
        asymp_lb = 2.0 * a * math.log(w_lb / (2.0 * r))
        asymp_ub = 2.0 * a * math.log(w_ub / (2.0 * r))
        assert lb >= asymp_lb - r - a * math.exp(-a * kap / r) - 1e-12
        print(
            f"  r={r:.4f} (p={p:4d}): sup(Lam-pr) >= {lb:.4f}, "
            f"2a*log(w_lb/(2r))={asymp_lb:.4f}, 2a*log(w_ub/(2r))={asymp_ub:.4f}, "
            f"diff_lb={lb - asymp_lb:+.5f}"
        )


def main() -> None:
    test_L3_exact()
    test_algebraic_identities()
    test_theorem2_phase_diagram()
    test_corollary_lower_tail()
    print("\nALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
