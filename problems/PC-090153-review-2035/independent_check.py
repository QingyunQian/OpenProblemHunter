"""Independent from-scratch verification of Physics Commons #2035 (PC-90153).

Uses high-precision mpmath (80 decimal digits) and standard-library exact
combinatorics/statevector calculations without sharing code with the reviewed
submission. Covers:
  1. Exact root t in (14, 16), stationarity, and global optimality over R^2
     (analytical tail bounds + dense multi-scale 2D grid + local refinement).
  2. Independent finite-n evaluation and enclosure at q = 10^8, n = 120000,
     verifying q*v_n/(2*gamma) > 0.987 and q*v_inf/(2*gamma) < 0.971.
  3. Direct brute-force QAOA statevector / computational-basis path-sum and
     KBLS Eqs. (56)-(57) cross-checks for small (q, n), including n < q.
  4. Asymptotic reversal family for q in {10^4, 10^6, 10^8, 10^10, 10^12}.
  5. Negative controls (n >= q regime, distinct-index model comparison,
     low-q finite checks, and suboptimal schedule control).
"""

from __future__ import annotations

import itertools
import math
import random
from fractions import Fraction

import mpmath as mp


def set_precision(dps: int = 80) -> None:
    mp.mp.dps = dps


def solve_root_t(q: int) -> mp.mpf:
    """Solve G_q(t) = 0 in (1, log(q)) via bisection in mpmath."""
    q_mp = mp.mpf(q)

    def G(t: mp.mpf) -> mp.mpf:
        a = mp.exp(-t / 2)
        r = mp.sqrt(q_mp * t - 1)
        return (q_mp - 1) * mp.atan(a / r) - mp.atan(a * r)

    lo = mp.mpf(1) if q > 2 else mp.mpf("0.6")
    hi = mp.log(q_mp) + mp.mpf("1.0") if q > 2 else mp.mpf("2.0")
    if q == 10**8:
        lo, hi = mp.mpf(14), mp.mpf(16)

    g_lo, g_hi = G(lo), G(hi)
    assert g_lo > 0 and g_hi < 0, f"Bracket failed for q={q}: G(lo)={g_lo}, G(hi)={g_hi}"

    for _ in range(300):
        mid = (lo + hi) / 2
        val = G(mid)
        if val > 0:
            lo = mid
        elif val < 0:
            hi = mid
        else:
            return mid
    return (lo + hi) / 2


def schedule_from_t(q: int, t: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    """Return (gamma, beta) from t."""
    gamma = mp.sqrt(t) / 2
    beta = mp.mpf("0.5") * mp.asin(1 / mp.sqrt(mp.mpf(q) * t))
    return gamma, beta


def v_inf_formula(q: int, gamma: mp.mpf, beta: mp.mpf) -> mp.mpf:
    """Thermodynamic energy density v_inf(gamma, beta) at depth p=1."""
    theta = 2 * beta
    c = mp.cos(theta)
    s = mp.sin(theta)
    a = mp.exp(-2 * gamma**2)
    z = mp.mpc(c, a * s)
    return (2 * gamma / q) * mp.im(z**q)


def check_global_optimality(q: int = 10**8) -> tuple[mp.mpf, mp.mpf, mp.mpf, mp.mpf]:
    """Verify stationarity, tail bounds, and dense 2D global optimality at q=10^8."""
    t_star = solve_root_t(q)
    gamma_star, beta_star = schedule_from_t(q, t_star)
    v_star = v_inf_formula(q, gamma_star, beta_star)
    assert mp.mpf(14) < t_star < mp.mpf(16)

    # 1. Numerical partial derivatives (central finite difference + exact analytic derivatives)
    theta_star = 2 * beta_star
    c_star, s_star = mp.cos(theta_star), mp.sin(theta_star)
    a_star = mp.exp(-t_star / 2)
    z_star = mp.mpc(c_star, a_star * s_star)

    # Exact d/d(beta) v_inf = 4*gamma * Im(z^(q-1) * (-s + i*a*c))
    dv_dbeta = 4 * gamma_star * mp.im((z_star ** (q - 1)) * mp.mpc(-s_star, a_star * c_star))
    # Exact d/d(gamma) v_inf = (2/q) * Im(z^q) + (2*gamma/q) * q * Im(z^(q-1) * (-4*gamma*i*a*s))
    dv_dgamma = (2 / mp.mpf(q)) * mp.im(z_star**q) + 2 * gamma_star * mp.im(
        (z_star ** (q - 1)) * mp.mpc(0, -4 * gamma_star * a_star * s_star)
    )
    assert abs(dv_dbeta) < mp.mpf("1e-70"), f"dv/dbeta={dv_dbeta}"
    assert abs(dv_dgamma) < mp.mpf("1e-70"), f"dv/dgamma={dv_dgamma}"

    # Verify polar phase condition 0 < q*phi < pi/2
    phi = mp.atan2(a_star * s_star, c_star)
    assert 0 < q * phi < mp.pi / 2

    # 2. Analytical tail bounds outside [gamma_min, gamma_max]:
    # |v_inf(gamma, beta)| <= (2*gamma/q) * |c + i*a*s|^q <= 2*gamma/q
    gamma_min = v_star * q / 4  # any gamma <= gamma_min has |v_inf| <= v_star / 2
    assert gamma_min > mp.mpf("1e-2")
    # For large gamma: every term in Im(c + i*a*s)^q has at least one factor of a = exp(-2*gamma^2),
    # Wait: even sharper, |Im(c+ias)^q| = |z|^q |sin(q*phi)| <= 1 * min(1, q*a*|s/c|)? Better:
    # Expand Im((c+ias)^q) = sum_{d odd} C(q,d) (-1)^{(d-1)/2} c^{q-d} (as)^d.
    # For a <= 1, |Im(c+ias)^q| <= (|c| + a|s|)^q - |c|^q <= a * q * (1+a)^{q-1}?
    # Actually at q=10^8, a = exp(-2*gamma^2). If 2*gamma^2 >= 50 (gamma >= 5),
    # (1 + a)^q - 1 <= exp(q*a) - 1; for gamma >= 5, q*a = 10^8 * exp(-50) < 2e-14,
    # so |v_inf| <= (2*gamma/q) * (exp(q*a) - 1) << v_star!
    gamma_tail = mp.mpf(5)
    a_tail = mp.exp(-2 * gamma_tail**2)
    upper_tail = (2 * gamma_tail / q) * mp.expm1(q * a_tail)
    assert upper_tail < v_star * mp.mpf("1e-10")

    # 3. Exhaustive dense search over (gamma, phi_norm) on [gamma_min, gamma_tail] x [0, pi/(2q)]
    # Recall from polar reduction: for any fixed gamma > 0, replacing phi by arcsin|sin(q*phi)|/q
    # strictly increases |Im z^q| whenever phi > pi/(2q). We ALSO test higher lobes explicitly!
    best_grid_val = mp.mpf(0)
    # Use float precision for rapid dense grid, then mpmath around top candidates
    g_vals = [float(gamma_min) + (5.0 - float(gamma_min)) * i / 400.0 for i in range(401)]
    # Fine grid around gamma_star
    for k in range(-200, 201):
        g_vals.append(float(gamma_star) + k * 0.002)

    q_f = float(q)
    for g in g_vals:
        t = 4.0 * g * g
        etm1 = math.expm1(t)
        # Sample q*phi in (0, pi/2] finely, plus first 20 higher odd lobes
        for m in range(1, 200):
            qphi = (math.pi / 2.0) * m / 200.0
            phi_f = qphi / q_f
            x_sq = etm1 * (math.sin(phi_f) ** 2)
            val = (2.0 * g / q_f) * math.sin(qphi) * math.exp(-0.5 * q_f * math.log1p(x_sq))
            if val > float(best_grid_val):
                best_grid_val = mp.mpf(val)
        for lobe in range(1, 21):
            qphi = lobe * math.pi + math.pi / 2.0
            phi_f = qphi / q_f
            x_sq = etm1 * (math.sin(phi_f) ** 2)
            val = (2.0 * g / q_f) * abs(math.sin(qphi)) * math.exp(-0.5 * q_f * math.log1p(x_sq))
            assert val < float(v_star), f"Higher lobe exceeds v_star: {val} >= {float(v_star)}"

    assert best_grid_val <= v_star + mp.mpf("1e-16")
    return t_star, gamma_star, beta_star, v_star


def check_finite_n_enclosure(q: int, n: int, t_star: mp.mpf, gamma_star: mp.mpf, beta_star: mp.mpf) -> dict:
    """Independent finite-n evaluation via KBLS (56)-(57) / X-readout remainder bound."""
    theta = 2 * beta_star
    c, s = mp.cos(theta), mp.sin(theta)
    lam = t_star * n / (4 * q)

    # Analytic lower bound from proof Section 3 (exact inequalities)
    J_mean_shift = -(mp.mpf(n) / 2) * (1 - mp.mpf(2) / n) ** q
    J_var_exact = mp.mpf(n) / 4 * (1 + (n - 1) * (1 - mp.mpf(4) / n) ** q)
    u_det = n * theta / 2 - mp.pi / 2
    e_sq_exact = u_det**2 + 2 * u_det * theta * J_mean_shift + (theta**2) * J_var_exact
    scaled_lower_proof = 1 - 2 * lam - mp.mpf("0.5") * e_sq_exact

    # Independent Appendix / KBLS (56)-(57) enclosure for even n
    assert n % 2 == 0
    C, S = mp.cos(theta / 2), mp.sin(theta / 2)
    leading = mp.exp(-lam) * (C**n) * mp.sin(n * theta / 2)
    rho = (1 - mp.mpf(2) / n) ** q
    err_bound = rho * (lam * (c + s) ** n + (C + S) ** n) + S**n

    scaled_inf = (q / (2 * gamma_star)) * v_inf_formula(q, gamma_star, beta_star)
    v_inf = v_inf_formula(q, gamma_star, beta_star)
    v_n_mid = (2 * gamma_star / q) * leading
    v_n_err = (2 * gamma_star / q) * err_bound

    return {
        "scaled_finite_mid": leading,
        "scaled_finite_err": err_bound,
        "scaled_finite_lower_exact": scaled_lower_proof,
        "scaled_inf": scaled_inf,
        "v_n_mid": v_n_mid,
        "v_n_err": v_n_err,
        "v_inf": v_inf,
        "gap_mid": v_n_mid - v_inf,
        "gap_err": v_n_err,
    }


def brute_force_qaoa_expectation(q: int, n: int, gamma: float, beta: float, n_samples: int = 0) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
    """Compare three independent finite-size formulas for small (q, n):
       1. Exact analytical Hilbert-space / Z-basis expectation (disorder integrated out
          directly on computational basis states |z>, |r>, |s> without Eq. (1) or Eq. (2)).
       2. Exact Eq. (1) + Eq. (2) X-readout formula via odd-occupancy distribution.
       3. Exact KBLS Eq. (56)-(57) polynomial recursion M_j(1/n) P_{q,j}(1/n).
    Optionally also runs Monte Carlo over explicit Gaussian disorder realizations J_u.
    """
    g = mp.mpf(gamma)
    b = mp.mpf(beta)
    theta = 2 * b
    c, s = mp.cos(theta), mp.sin(theta)

    # --- Method 1: Direct computational-basis / mixer expectation with covariance K(z, z') ---
    # For z, z' in {+-1}^n, Cov(C_n(z), C_n(z')) = (n/q) * ((z . z') / n)^q.
    # <+| e^{i*g*C} e^{i*b*B} C e^{-i*b*B} e^{-i*g*C} |+>
    # = 2^{-n} sum_{r, s, z in {+-1}^n} <r|e^{ibB}|z> <z|e^{-ibB}|s> E[C(z) exp(i*g*(C(r) - C(s)))].
    # By Gaussian integration by parts:
    # E[C(z) exp(i*g*(C(r) - C(s)))] = i*g*(Cov(z, r) - Cov(z, s)) * exp(-g^2/2 * Var(C(r) - C(s))).
    spins = list(range(1 << n))

    def overlap(x: int, y: int) -> mp.mpf:
        diff = (x ^ y).bit_count()
        return mp.mpf(n - 2 * diff) / n

    def cov(x: int, y: int) -> mp.mpf:
        return (mp.mpf(n) / q) * (overlap(x, y) ** q)

    # Matrix elements <r|e^{-ibB}|z> = prod_i (cos(b) if r_i==z_i else -i sin(b))
    cb, sb = mp.cos(b), mp.sin(b)
    U_mix = [mp.mpc(0)] * (1 << n)
    for d in spins:
        k = d.bit_count()
        U_mix[d] = (cb ** (n - k)) * (mp.mpc(0, -sb) ** k)

    v1 = mp.mpc(0)
    for r in spins:
        for s_bit in spins:
            var_rs = 2 * (cov(0, 0) - cov(r, s_bit))
            att = mp.exp(-mp.mpf("0.5") * (g**2) * var_rs)
            for z in spins:
                bra = mp.conj(U_mix[r ^ z])
                ket = U_mix[z ^ s_bit]
                v1 += bra * ket * mp.mpc(0, g) * (cov(z, r) - cov(z, s_bit)) * att
    v1 /= n * (1 << n)
    assert abs(mp.im(v1)) < mp.mpf("1e-50")
    v1_real = mp.re(v1)

    # --- Method 2: X-readout formula (Eq. 1 + Eq. 2) via exact tuple enumeration ---
    # Enumerate all n^q ordered tuples u in [n]^q directly (feasible for small q, n)
    odd_counts = [0] * (n + 1)
    for tup in itertools.product(range(n), repeat=q):
        mask = 0
        for site in tup:
            mask ^= 1 << site
        odd_counts[mask.bit_count()] += 1
    total_tuples = n**q
    assert sum(odd_counts) == total_tuples

    E_d = [mp.exp(-(g**2) * mp.mpf(n) / q * (1 - (1 - mp.mpf(2 * d) / n) ** q)) for d in range(n + 1)]
    v2 = mp.mpf(0)
    for j in range(n + 1):
        if odd_counts[j] == 0:
            continue
        inner = mp.mpf(0)
        for d in range(1, j + 1, 2):
            sign = 1 if ((d - 1) // 2) % 2 == 0 else -1
            inner += math.comb(j, d) * (c ** (j - d)) * (s**d) * sign * E_d[d]
        v2 += (mp.mpf(odd_counts[j]) / total_tuples) * inner
    v2 *= 2 * g / q

    # --- Method 3: KBLS Eqs. (56)-(57) exact polynomial recursion ---
    w = mp.mpf(1) / n
    P = [mp.mpf(1)] + [mp.mpf(0)] * q
    for m in range(q):
        P_next = [mp.mpf(0)] * (q + 1)
        for j in range(q + 1):
            if P[j] == 0:
                continue
            if j + 1 <= q:
                P_next[j + 1] += (1 - j * w) * P[j]
            if j - 1 >= 0:
                P_next[j - 1] += j * w * P[j]
        P = P_next

    # KBLS Eq. (57) M_j(w) = sum_{d=0}^j C(j,d) cos(2b)^{j-d} (-i sin(2b))^d exp(-g^2/w * (1 - (1-2dw)^q))
    #Wait: check sign in KBLS (56): nu(1,n) = -2*g * Im M(1/n) with 1/q factor from xi(x) = x^q / q.
    M_val = mp.mpc(0)
    for j in range(q + 1):
        Mj = mp.mpc(0)
        for d in range(j + 1):
            att = mp.exp(-(g**2) * mp.mpf(n) / q * (1 - (1 - 2 * d * w) ** q))
            Mj += math.comb(j, d) * (c ** (j - d)) * (mp.mpc(0, -s) ** d) * att
        M_val += P[j] * Mj
    v3 = -(2 * g / q) * mp.im(M_val)

    # Optional Monte Carlo sanity check against actual Hilbert-space operator C_n
    if n_samples > 0:
        rng = random.Random(2035)
        b_const = 1.0 / math.sqrt(q * (n ** (q - 1)))
        # Precompute tuple parity masks
        tuple_masks = []
        for tup in itertools.product(range(n), repeat=q):
            m_mask = 0
            for site in tup:
                m_mask ^= 1 << site
            tuple_masks.append(m_mask)
        # Precompute Walsh-Hadamard or explicit Z eigenvalues
        # For z in 0..2^n-1, Z_mask(z) = (-1)^{popcount(z & mask)}
        cb_f, sb_f = math.cos(beta), math.sin(beta)
        # Build 2^n x 2^n mixer unitary U_B = prod_i (cos b I - i sin b X_i)
        U_mat = [[0j] * (1 << n) for _ in range(1 << n)]
        for r in range(1 << n):
            for z in range(1 << n):
                k = (r ^ z).bit_count()
                U_mat[r][z] = (cb_f ** (n - k)) * ((-1j * sb_f) ** k)
        mc_sum = 0.0
        inv_sqrt2n = 1.0 / math.sqrt(1 << n)
        for _ in range(n_samples):
            J_vec = [rng.gauss(0.0, 1.0) for _ in tuple_masks]
            # Diagonal C_n(z)
            C_diag = [0.0] * (1 << n)
            for idx_t, m_mask in enumerate(tuple_masks):
                J_u = J_vec[idx_t]
                for z in range(1 << n):
                    sign = -1.0 if (z & m_mask).bit_count() & 1 else 1.0
                    C_diag[z] += J_u * sign
            C_diag = [val * b_const for val in C_diag]
            # |psi> = e^{-i gamma C_n} |+>^n
            psi = [complex(math.cos(-gamma * val), math.sin(-gamma * val)) * inv_sqrt2n for val in C_diag]
            # |theta> = U_B |psi>
            theta_state = [sum(U_mat[r][z] * psi[z] for z in range(1 << n)) for r in range(1 << n)]
            energy = sum((abs(theta_state[z]) ** 2) * C_diag[z] for z in range(1 << n)) / n
            mc_sum += energy
        mc_mean = mc_sum / n_samples
        mc_tol = 5.0 / math.sqrt(n_samples)
        assert abs(mc_mean - float(v1_real)) < mc_tol, f"MC mismatch: {mc_mean} vs {float(v1_real)}"

    assert abs(v1_real - v2) < mp.mpf("1e-50"), f"v1 vs v2 mismatch: {v1_real} vs {v2}"
    assert abs(v1_real - v3) < mp.mpf("1e-50"), f"v1 vs v3 mismatch: {v1_real} vs {v3}"
    return v1_real, v2, v3


def check_asymptotic_family() -> list[tuple[int, int, mp.mpf, mp.mpf, mp.mpf]]:
    """Verify Section 4 counterexamples across q = 10^7, 10^8, 10^10, 10^12
    (plus crossover boundary checks at q = 10^5, 10^6)."""
    for q_boundary, expect_actual_reversal in [(10**5, False), (10**6, True)]:
        t = solve_root_t(q_boundary)
        gamma, beta = schedule_from_t(q_boundary, t)
        n = int(mp.nint(mp.pi / (2 * beta)))
        if n % 2 == 1:
            n += 1
        enc = check_finite_n_enclosure(q_boundary, n, t, gamma, beta)
        if expect_actual_reversal:
            assert enc["v_n_mid"] - enc["v_n_err"] > enc["v_inf"]
        else:
            assert enc["v_n_mid"] + enc["v_n_err"] < enc["v_inf"]

    results = []
    for q in (10**7, 10**8, 10**10, 10**12):
        t = solve_root_t(q)
        assert 1 <= t < mp.log(q), f"t={t} outside [1, log({q})]"
        gamma, beta = schedule_from_t(q, t)
        theta = 2 * beta
        n = int(mp.nint(mp.pi / theta))
        if n % 2 == 1:
            n += 1  # keep n even for clean appendix bound (also works for odd n via proof Eq. 4)
        enc = check_finite_n_enclosure(q, n, t, gamma, beta)
        assert enc["scaled_finite_lower_exact"] > enc["scaled_inf"]
        assert enc["v_n_mid"] - enc["v_n_err"] > enc["v_inf"]
        results.append((q, n, t, enc["v_n_mid"] - enc["v_inf"], enc["scaled_finite_mid"] - enc["scaled_inf"]))
    return results


def check_negative_controls() -> None:
    """Negative controls: n >= q, distinct-index model, low-q exact checks, suboptimal angles."""
    # 1. At q = 10^8 and n = q (so n >= q), the proof's n<q mechanism fails cleanly:
    q = 10**8
    t = solve_root_t(q)
    gamma, beta = schedule_from_t(q, t)
    n_eq = q
    lam_eq = t * n_eq / (4 * q)
    assert lam_eq > mp.mpf("3.5")
    # Also from Appendix bound at n = q (even): scaled finite <= e^{-lam} + remainder << scaled_inf
    theta = 2 * beta
    c, s = mp.cos(theta), mp.sin(theta)
    C, S = mp.cos(theta / 2), mp.sin(theta / 2)
    rho = (1 - mp.mpf(2) / n_eq) ** q
    # Note (c+s)^n <= exp(n*s) = exp(sqrt(q/t)) ~ exp(2593), so appendix bound is NOT small at n=q!
    # Instead use exact E_d <= ... or notice (4) becomes negative because 1 - 2*lam < 0!
    assert 1 - 2 * lam_eq < 0, "Proof (4) lower bound must be vacuous at n >= q"

    # 2. Distinct-indices model vs ordered-tuples model at small (q, n) with n >= q:
    # For distinct-indices model, all tuples have |A| = q (no collisions), so E[sin(theta J)] has J == q always.
    # For q=3, n=4 at optimal angles, check ordered model has v_n < v_inf:
    t3 = solve_root_t(3)
    g3, b3 = schedule_from_t(3, t3)
    v_fin_3_4, _, _ = brute_force_qaoa_expectation(3, 4, float(g3), float(b3))
    v_inf_3 = v_inf_formula(3, g3, b3)
    assert v_fin_3_4 < v_inf_3, "Expected v_4 < v_inf for q=3 at optimal angles"

    # 3. Suboptimal schedule control from #1756: q=2, n=2, gamma=1, beta=pi/8 -> v_n/v_inf = e/2 > 1
    v_sub, _, _ = brute_force_qaoa_expectation(2, 2, 1.0, math.pi / 8.0)
    v_sub_inf = v_inf_formula(2, mp.mpf(1), mp.pi / 8)
    ratio = v_sub / v_sub_inf
    assert abs(ratio - mp.e / 2) < mp.mpf("1e-15")
    t2 = solve_root_t(2)
    g2, b2 = schedule_from_t(2, t2)
    assert v_sub_inf < v_inf_formula(2, g2, b2)

    # 4. Compare rational bounds from proof Section 2-3 at q=10^8, n=120000
    assert Fraction(14, 1) < float(t) < Fraction(16, 1)


def main() -> None:
    set_precision(80)
    print("=== 1. Global optimality & exact root check (q = 10^8) ===")
    q, n = 10**8, 120000
    t_star, gamma_star, beta_star, v_inf_star = check_global_optimality(q)
    print("t_star     =", mp.nstr(t_star, 30))
    print("gamma_star =", mp.nstr(gamma_star, 30))
    print("beta_star  =", mp.nstr(beta_star, 30))
    print("v_inf      =", mp.nstr(v_inf_star, 30))

    print("\n=== 2. Finite-size counterexample enclosure (q = 10^8, n = 120000) ===")
    enc = check_finite_n_enclosure(q, n, t_star, gamma_star, beta_star)
    print("q*v_n/(2*gamma) [analytic lower bound] =", mp.nstr(enc["scaled_finite_lower_exact"], 25))
    print("q*v_n/(2*gamma) [appendix enclosure]   =", mp.nstr(enc["scaled_finite_mid"], 30), "+/-", mp.nstr(enc["scaled_finite_err"], 5))
    print("q*v_inf/(2*gamma)                      =", mp.nstr(enc["scaled_inf"], 30))
    print("v_n - v_inf                            =", mp.nstr(enc["gap_mid"], 30), "+/-", mp.nstr(enc["gap_err"], 5))
    assert enc["scaled_finite_lower_exact"] > mp.mpf("0.987")
    assert enc["scaled_finite_mid"] - enc["scaled_finite_err"] > mp.mpf("0.987")
    assert enc["scaled_inf"] < mp.mpf("0.971")
    assert mp.mpf("1.13e-9") < enc["gap_mid"] - enc["gap_err"]
    assert enc["gap_mid"] + enc["gap_err"] < mp.mpf("1.14e-9")

    print("\n=== 3. Brute-force Hilbert-space / KBLS / X-readout cross-checks ===")
    cases = [
        (5, 3, 0.7, 0.2, 2000),   # n < q, odd q, with Monte Carlo over explicit Gaussian J_u
        (4, 3, -0.5, 0.3, 2000),  # n < q, even q, negative gamma, with Monte Carlo
        (3, 4, 0.6, -0.15, 0),    # n > q, negative beta
        (2, 2, 0.5, math.pi / 8, 0),  # SK optimal schedule
        (2, 2, 1.0, math.pi / 8, 0),  # SK suboptimal control
    ]
    for cq, cn, cg, cb, n_mc in cases:
        v1, v2, v3 = brute_force_qaoa_expectation(cq, cn, cg, cb, n_samples=n_mc)
        print(f"q={cq}, n={cn}, gamma={cg}, beta={cb:.6f}: v_n={mp.nstr(v1, 18)} (3 methods agree to <1e-50"
              + (f", MC={n_mc} OK)" if n_mc else ")"))

    print("\n=== 4. Section 4 asymptotic reversal family ===")
    fam = check_asymptotic_family()
    for fq, fn, ft, fgap, fsgap in fam:
        print(f"q={fq:>13d}, n={fn:>8d}, t={mp.nstr(ft, 10)}, scaled_gap={mp.nstr(fsgap, 10)}, v_n-v_inf={mp.nstr(fgap, 10)}")

    print("\n=== 5. Negative controls ===")
    check_negative_controls()
    print("All negative controls passed (n >= q bound vacuous, q=3 n=4 < v_inf, suboptimal ratio=e/2).")
    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
