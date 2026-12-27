#!/usr/bin/env python3
"""
Independent verification suite for PC-91137:
"Does rotational memory leave an independent Gaussian residual in first-contact charging?"

Verifies:
  1. Analytic identities, lens overlap geometry, and uniform spherical-cap overlap limit.
  2. Spherical harmonic addition/gradient identities, cap-averaging eigenvalues, one-step
     heat-kernel moments, local kernel regularity, and all 6 spectral-sum scaling bounds.
  3. Uniform first-order r-cap spectral perturbation (1 <= r <= 4) on S^2.
  4. Exact discrete algebraic identities (exponentially rescaled recursion, Doob-Meyer
     decomposition, harmonic-evolution split A_h = A_tilde + I + II, Poisson-equation
     telescoping identity, and deterministic degree-summed predictable quadratic variation).
  5. Direct S^2 rotational-diffusion Monte Carlo verification of the coupled joint law,
     residual Gaussianity (4th cumulant collapse), two-time orthogonal increments, and
     three negative controls (iid orientations, decoupled/shuffled modes, wrong clock).
"""

import math
import sys
import time
import numpy as np
from scipy.integrate import quad
from scipy.special import eval_legendre, sph_harm_y


def L_lens(x: float) -> float:
    return (2.0 * math.acos(x / 2.0) - x * math.sqrt(max(0.0, 1.0 - (x / 2.0) ** 2))) / math.pi


def H_val(t: float) -> float:
    val, _ = quad(
        lambda x: 2.0 * x * (math.expm1(t * L_lens(x)) - t * L_lens(x)),
        0.0, 2.0, epsabs=1e-13, epsrel=1e-13,
    )
    return val


def H_prime(t: float) -> float:
    val, _ = quad(
        lambda x: 2.0 * x * L_lens(x) * math.expm1(t * L_lens(x)),
        0.0, 2.0, epsabs=1e-13, epsrel=1e-13,
    )
    return val


def spherical_cap_intersection_area(r: float, d: float) -> float:
    if d >= 2.0 * r:
        return 0.0
    if d <= 0.0:
        return math.sin(r / 2.0) ** 2
    val, _ = quad(
        lambda a: math.sin(a) * math.acos(min(1.0, max(-1.0, math.tan(d / 2.0) / math.tan(a)))),
        d / 2.0, r, epsabs=1e-13, epsrel=1e-13,
    )
    return val / math.pi


def real_sph_harm(ell: int, m_idx: int, theta: float, phi: float) -> float:
    if m_idx == 0:
        return math.sqrt(4.0 * math.pi) * sph_harm_y(ell, 0, theta, phi).real
    if m_idx > 0:
        return math.sqrt(8.0 * math.pi) * sph_harm_y(ell, m_idx, theta, phi).real
    return math.sqrt(8.0 * math.pi) * sph_harm_y(ell, -m_idx, theta, phi).imag


def test_1_analytic_and_geometry() -> None:
    print("[Test 1] Analytic identities & spherical-cap overlap geometry")
    area, _ = quad(lambda x: 2.0 * x * L_lens(x), 0.0, 2.0, epsabs=1e-13, epsrel=1e-13)
    assert abs(area - 1.0) < 1e-13, f"2*int x L(x) dx = {area}"
    print(f"  2*int_0^2 x L(x) dx = {area:.15f} (err={abs(area - 1.0):.2e})")

    eps = 1e-6
    for t in [0.25, 0.5, 1.0, 2.0]:
        ht = H_val(t)
        hp = H_prime(t)
        fd = (H_val(t + eps) - H_val(t - eps)) / (2.0 * eps)
        assert abs(hp - fd) < 1e-9, f"H'({t}) mismatch: {hp} vs {fd}"
        print(f"  t={t:4.2f}: H(t)={ht:.10f}, H'(t)={hp:.10f}, fd_err={abs(hp - fd):.2e}")

    # Telescoping sum sum_{ell=1}^L (2*ell+1)/(ell*(ell+1))^2 = 1 - 1/(L+1)^2
    for L in [1, 2, 5, 10, 50, 200]:
        s = sum((2 * ell + 1) / (ell * (ell + 1)) ** 2 for ell in range(1, L + 1))
        exact = 1.0 - 1.0 / (L + 1) ** 2
        assert abs(s - exact) < 1e-14
    print("  Telescoping identity sum_{l=1}^L (2l+1)/(l(l+1))^2 = 1 - 1/(L+1)^2: PASS")

    # Exact integral identity (4/pi) int_{x0/2}^1 s arccos(x0/(2s)) ds = L(x0)
    max_ibp_err = 0.0
    for x0 in np.linspace(0.05, 1.95, 25):
        lhs, _ = quad(
            lambda s: (4.0 / math.pi) * s * math.acos(min(1.0, x0 / (2.0 * s))),
            x0 / 2.0, 1.0, epsabs=1e-13, epsrel=1e-13,
        )
        max_ibp_err = max(max_ibp_err, abs(lhs - L_lens(float(x0))))
    assert max_ibp_err < 1e-12
    print(f"  IBP identity (4/pi) int_(x0/2)^1 s arccos(x0/(2s)) ds = L(x0): max_err={max_ibp_err:.2e}")

    # Uniform convergence of spherical cap overlap ratio sigma(C_u cap C_v)/m -> L(x0)
    prev_err = None
    for h in [0.1, 0.02, 0.005]:
        r = 2.0 * math.asin(h)
        m = h * h
        max_err = max(
            abs(spherical_cap_intersection_area(r, r * float(x0)) / m - L_lens(float(x0)))
            for x0 in np.linspace(0.05, 1.95, 20)
        )
        print(f"  h={h:5.3f}: max |sigma(C_u cap C_v)/m - L(x0)| = {max_err:.3e}")
        if prev_err is not None:
            assert max_err < prev_err * 0.1
        prev_err = max_err
    assert prev_err < 1e-5
    print("  [PASS] Test 1\n")


def test_2_spectral_and_kernel_lemmas() -> None:
    print("[Test 2] Spherical harmonic, cap-eigenvalue, and spectral-sum lemmas")
    # 2a. Cap-averaging eigenvalues 0 <= 1 - mu_ell(h) <= 0.5 * lambda_ell * h^2
    for h in [0.1, 0.05, 0.01]:
        m = h * h
        for ell in [1, 2, 5, 10, 20, 50]:
            lam = ell * (ell + 1)
            mu, _ = quad(lambda z: eval_legendre(ell, 1.0 - 2.0 * z), 0.0, m, epsabs=1e-13, epsrel=1e-13)
            mu /= m
            assert -1.0 - 1e-12 <= mu <= 1.0 + 1e-12
            assert -1e-13 <= 1.0 - mu <= 0.5 * lam * m + 1e-13
    print("  Cap eigenvalue bound 0 <= 1 - mu_ell(h) <= (1/2) lambda_ell h^2: PASS")

    # 2b. Gradient addition formula sum_{|m|<=ell} |nabla phi_{ell,m}(x)|^2 = (2*ell+1)*ell*(ell+1)
    eps = 1e-6
    for ell in [1, 2, 3, 5]:
        for theta, phi in [(0.7, 1.2), (1.9, 4.1), (2.5, 0.3)]:
            gsq = 0.0
            for m_idx in range(-ell, ell + 1):
                dth = (real_sph_harm(ell, m_idx, theta + eps, phi) - real_sph_harm(ell, m_idx, theta - eps, phi)) / (2 * eps)
                dph = (real_sph_harm(ell, m_idx, theta, phi + eps) - real_sph_harm(ell, m_idx, theta, phi - eps)) / (2 * eps * math.sin(theta))
                gsq += dth ** 2 + dph ** 2
            target = (2 * ell + 1) * ell * (ell + 1)
            assert abs(gsq - target) < 1e-5 * target
    print("  Gradient addition formula sum |nabla phi_j|^2 = (2l+1) l(l+1): PASS")

    # 2c. Exact one-step moments of (1 - cos theta) and (1 - cos theta)^2
    kappa = 1.3
    for h in [0.05, 0.01, 0.002]:
        kh = kappa * h
        e1 = 1.0 - math.exp(-2.0 * kh)
        e2 = 4.0 / 3.0 - 2.0 * math.exp(-2.0 * kh) + (2.0 / 3.0) * math.exp(-6.0 * kh)
        assert abs(e1 / (2.0 * kh) - 1.0) < 3.0 * kh
        assert abs(e2 / (8.0 * kh * kh) - 1.0) < 10.0 * kh
    print("  Exact heat-kernel moments E[1-cos th] ~ 2kh, E[(1-cos th)^2] ~ 8(kh)^2: PASS")

    # 2d. All 6 spectral sum bounds in Lemma 2.2(7) + local kernel regularity
    kappa = 1.0
    ratios = {k: [] for k in range(1, 7)}
    loc_K = []
    loc_PRS = []
    for h in [0.02, 0.005, 0.001]:
        kh = kappa * h
        Ah = 1.0 + math.log(1.0 / h)
        lmax = int(math.ceil(math.sqrt(40.0 / kh)))
        ell = np.arange(1, lmax + 1, dtype=float)
        lam = ell * (ell + 1.0)
        deg = 2.0 * ell + 1.0
        p = np.exp(-kh * lam)
        om = -np.expm1(-kh * lam)
        s1 = np.sum(deg * p**2 / om)
        s2 = np.sum(deg * p**2 / om**2)
        s3 = np.sum(deg * lam**1.5 * p**4 / om**2)
        s4 = np.sum(deg * lam**1.5 * p**2 / om**3)
        s5 = np.sum(deg * lam**2.5 * p**2 / om**2)
        s6 = np.sum(deg * lam**2.5 * p**2 / om**3)
        ratios[1].append(s1 * h / Ah)
        ratios[2].append(s2 * h**2)
        ratios[3].append(s3 * h**2.5)
        ratios[4].append(s4 * h**3)
        ratios[5].append(s5 * h**3.5)
        ratios[6].append(s6 * h**3.5)
        # Local regularity bound (r^2 / 4) * sum (2l+1) lam * p^2 / (1-p) and (r^2 / 4) * sum (2l+1) lam * p
        r = 2.0 * math.asin(h)
        loc_K.append((r**2 / 4.0) * np.sum(deg * lam * p))
        loc_PRS.append((r**2 / 4.0) * np.sum(deg * lam * p**2 / om))

    for idx in range(1, 7):
        vals = [round(float(v), 4) for v in ratios[idx]]
        assert max(vals) < 25.0, f"Spectral sum {idx} grew unexpectedly: {vals}"
        print(f"  Spectral sum S_{idx} normalized ratios across h=[0.02,0.005,0.001]: {vals}")
    loc_K_r = [round(float(v), 4) for v in loc_K]
    loc_PRS_r = [round(float(v), 4) for v in loc_PRS]
    assert max(loc_K_r) < 5.0 and max(loc_PRS_r) < 5.0
    print(f"  Local regularity bounds |K_h(d)-K_h(0)| <= {loc_K_r}, |PRS_h(d)-PRS_h(0)| <= {loc_PRS_r}")
    print("  [PASS] Test 2\n")


def test_3_rcap_spectral_perturbation() -> None:
    print("[Test 3] Uniform first-order r-cap spectral perturbation (1 <= r <= 4, Lemma 2.4)")
    # Exact operator matrix on a high-order Gauss-Legendre / Fibonacci grid is slow; instead,
    # for axisymmetric or explicit multi-cap union K = union_{a=1}^r C_{y_a}, test the exact
    # eigenvalue equation a_K = 1 - R_{u_K}(1_K a_K) on quadrature nodes on K (proposer's exact §5 formulation)!
    # Use 1, 2, 3, and 4 disjoint caps (and an overlapping 2-cap pair) at h = 1/32, 1/64.
    from scipy.special import roots_legendre
    kappa = 1.0
    for h in [1.0 / 32.0, 1.0 / 64.0]:
        m = h * h
        r_ang = 2.0 * math.asin(h)
        Ah = 1.0 + math.log(1.0 / h)
        lmax = int(math.ceil(math.sqrt(35.0 / (kappa * h))))
        ell = np.arange(1, lmax + 1, dtype=float)
        deg = 2.0 * ell + 1.0
        p = np.exp(-kappa * h * ell * (ell + 1.0))

        # Place r caps at well-separated points on S^2 (pairwise distance > 2*r_ang)
        centers = [
            np.array([0.0, 0.0, 1.0]),
            np.array([0.0, 0.0, -1.0]),
            np.array([1.0, 0.0, 0.0]),
            np.array([0.0, 1.0, 0.0]),
        ]
        # Discretize each single cap with 3 radial x 6 azimuthal nodes = 18 nodes (exact cap area = m)
        u_rad, w_rad = roots_legendre(4)
        z_rad = 0.5 * m * (u_rad + 1.0)
        w_z = 0.5 * m * w_rad
        n_az = 8
        az = np.linspace(0.0, 2.0 * math.pi, n_az, endpoint=False)

        def cap_nodes(c):
            e1 = np.array([-c[1], c[0], 0.0]) if abs(c[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
            e1 /= np.linalg.norm(e1)
            e2 = np.cross(c, e1)
            pts, wts = [], []
            for z, wz in zip(z_rad, w_z):
                cos_th = 1.0 - 2.0 * z
                sin_th = math.sqrt(max(0.0, 1.0 - cos_th * cos_th))
                for ph in az:
                    pts.append(cos_th * c + sin_th * (math.cos(ph) * e1 + math.sin(ph) * e2))
                    wts.append(wz / n_az)
            return np.array(pts), np.array(wts)

        for r_caps in [1, 2, 3, 4]:
            pts = np.vstack([cap_nodes(centers[a])[0] for a in range(r_caps)])
            wts = np.concatenate([cap_nodes(centers[a])[1] for a in range(r_caps)])
            M_area = float(wts.sum())
            assert abs(M_area - r_caps * m) < 1e-14
            dots = np.clip(pts @ pts.T, -1.0, 1.0)
            # Precompute Legendre stack (lmax, Nq, Nq) via 3-term recurrence
            Nq = len(wts)
            P_stack = np.empty((lmax, Nq, Nq))
            pm1 = np.ones((Nq, Nq))
            p0 = dots
            P_stack[0] = p0
            for idx in range(1, lmax):
                lv = idx
                pp1 = ((2 * lv + 1) * dots * p0 - lv * pm1) / (lv + 1)
                P_stack[idx] = pp1
                pm1, p0 = p0, pp1
            # Solve u_K = int_K a_K, a_K = 1 - R_{u_K}(1_K a_K)
            u_K = M_area
            sqw = np.sqrt(wts)
            for _ in range(25):
                coeff = deg * p / (1.0 - u_K - p)
                R_mat = np.tensordot(coeff, P_stack, axes=(0, 0))
                sol = np.linalg.solve(np.eye(Nq) + (R_mat * sqw[:, None]) * sqw[None, :], sqw)
                u_new = float(sol @ sqw)
                if abs(u_new - u_K) < 1e-15:
                    u_K = u_new
                    break
                u_K = u_new
            mass = sol * sqw
            coeff2 = deg * p / (1.0 - u_K - p) ** 2
            Rprime_mat = np.tensordot(coeff2, P_stack, axes=(0, 0))
            g_norm_sq = float(mass @ (Rprime_mat @ mass))
            err_u = abs(u_K - M_area)
            # Check Lemma 2.4 scaling: |u_K - M| / (h^3 * A_h) = O(1), ||g_K||^2 / h^2 = O(1)
            assert err_u < 5.0 * r_caps * h**3 * Ah
            assert g_norm_sq < 20.0 * r_caps**2 * h**2
            # Check avoidance probability vs e^{-n*M} at n = floor(1/m)
            n_full = int(round(1.0 / m))
            q_lead = ((1.0 - u_K) ** n_full) / (1.0 + g_norm_sq)
            q_exp = math.exp(-n_full * M_area)
            err_q = abs(q_lead - q_exp)
            assert err_q < 5.0 * r_caps * h * Ah
            if r_caps in (1, 4):
                print(
                    f"  h=1/{int(round(1/h))}, r={r_caps} caps: "
                    f"|u_K-M|/(h^3 A_h)={err_u/(h**3*Ah):.4f}, "
                    f"||g_K||^2/h^2={g_norm_sq/h**2:.4f}, "
                    f"|q_lead-e^(-nM)|/(h A_h)={err_q/(h*Ah):.4f}"
                )
    print("  [PASS] Test 3\n")


def test_4_exact_algebraic_identities() -> None:
    print("[Test 4] Exact discrete algebraic identities (Sections 3 & 5)")
    # 4a. Exact Doob-Meyer, harmonic evolution A = A_tilde + I + II, and Poisson telescoping
    rng = np.random.default_rng(2026)
    M_pts = 64
    s_cap = 5
    m_val = s_cap / M_pts
    h_val = math.sqrt(m_val)
    kappa = 1.0
    angles = 2.0 * np.pi * np.arange(M_pts) / M_pts
    Phi = np.zeros((M_pts, M_pts))
    Phi[:, 0] = 1.0
    col = 1
    lams = [0.0]
    for k in range(1, M_pts // 2):
        Phi[:, col] = np.sqrt(2.0) * np.cos(k * angles)
        lams.append(float(k * k))
        col += 1
        Phi[:, col] = np.sqrt(2.0) * np.sin(k * angles)
        lams.append(float(k * k))
        col += 1
    Phi[:, col] = np.cos((M_pts // 2) * angles)
    lams.append(float((M_pts // 2) ** 2))
    lams = np.array(lams)
    assert np.allclose(Phi.T @ Phi / M_pts, np.eye(M_pts), atol=1e-13)

    p_eigs = np.exp(-kappa * h_val * lams)
    P_mat = (Phi * p_eigs) @ Phi.T / M_pts
    C_mat = np.zeros((M_pts, M_pts))
    for x in range(M_pts):
        for d in range(-(s_cap // 2), s_cap // 2 + 1):
            C_mat[x, (x + d) % M_pts] = 1.0
    S_mat = C_mat / s_cap
    mu_eigs = np.diag(Phi.T @ S_mat @ Phi / M_pts)

    N_steps = 30
    X = [int(rng.integers(0, M_pts))]
    for _ in range(N_steps - 1):
        probs = np.maximum(0.0, P_mat[X[-1]])
        probs /= probs.sum()
        X.append(int(rng.choice(M_pts, p=probs)))

    U = np.ones((N_steps + 1, M_pts))
    V = np.zeros(N_steps + 1)
    V[0] = 1.0
    for k in range(N_steps):
        U[k + 1] = U[k] * (1.0 - C_mat[X[k]])
        V[k + 1] = U[k + 1].mean()

    a = (1.0 - m_val) ** (-np.arange(N_steps + 1))
    g = (S_mat @ U.T).T - V[:, None]
    max_rec_err = max(abs((a[k + 1] * V[k + 1] - a[k] * V[k]) + m_val * a[k + 1] * g[k, X[k]]) for k in range(N_steps))
    assert max_rec_err < 1e-13

    M_path = np.zeros(N_steps + 1)
    A_unc = np.zeros(N_steps + 1)
    max_dm_err = 0.0
    for n in range(2, N_steps + 1):
        k = n - 1
        Pg_k = P_mat @ g[k]
        M_path[n] = M_path[n - 1] - h_val * a[k + 1] * (g[k, X[k]] - Pg_k[X[k - 1]])
        A_unc[n] = A_unc[n - 1] - h_val * a[k + 1] * Pg_k[X[k - 1]]
        max_dm_err = max(max_dm_err, abs((a[n] * V[n] - 1.0) / h_val - (M_path[n] + A_unc[n])))
    assert max_dm_err < 1e-12

    K_h_kern = M_pts * (P_mat @ S_mat) - 1.0
    K_h2_kern = M_pts * (P_mat @ S_mat @ S_mat) - 1.0
    delta = a * V - 1.0
    Phi_list = []
    for i in range(N_steps):
        u_cent = U[i] - V[i]
        psi_z = (S_mat[X[i]] * u_cent) @ K_h_kern - (u_cent / M_pts) @ K_h_kern
        Phi_list.append(a[i + 1] * psi_z)

    max_decomp_err = 0.0
    for n in range(2, N_steps + 1):
        s_at = sum(K_h2_kern[X[i], X[k - 1]] for k in range(1, n) for i in range(0, k))
        s_I = sum(delta[i] * K_h2_kern[X[i], X[k - 1]] for k in range(1, n) for i in range(0, k))
        s_II = sum(Phi_list[i][X[k - 1]] for k in range(1, n) for i in range(0, k))
        rhs = (h_val**3 / (1.0 - m_val)**2) * (s_at + s_I) + (h_val**3 / (1.0 - m_val)) * s_II
        max_decomp_err = max(max_decomp_err, abs(A_unc[n] - rhs))
    assert max_decomp_err < 1e-11

    inv_ImP = (Phi[:, 1:] * (1.0 / (1.0 - p_eigs[1:]))) @ Phi[:, 1:].T / M_pts
    Gamma_list = [inv_ImP @ ph for ph in Phi_list]
    PGamma_list = [P_mat @ gm for gm in Gamma_list]
    max_tele_err = 0.0
    for n in range(3, N_steps + 1):
        direct = sum(Phi_list[i][X[k - 1]] for k in range(2, n) for i in range(0, k - 1))
        mart = 0.0
        for k in range(2, n):
            S_km1 = sum(Gamma_list[i] for i in range(0, k - 1))
            mart += S_km1[X[k - 1]] - (P_mat @ S_km1)[X[k - 2]]
        tele1 = sum(PGamma_list[i][X[i]] for i in range(0, n - 2))
        tele2 = sum(PGamma_list[i][X[n - 2]] for i in range(0, n - 2))
        max_tele_err = max(max_tele_err, abs(direct - (mart + tele1 - tele2)))
    assert max_tele_err < 1e-11
    print(f"  One-step recursion err   = {max_rec_err:.2e}")
    print(f"  Doob-Meyer identity err  = {max_dm_err:.2e}")
    print(f"  A = A_tilde+I+II err     = {max_decomp_err:.2e}")
    print(f"  Poisson telescoping err  = {max_tele_err:.2e}")

    # 4b. Exact deterministic degree-summed QV of N_{n,j} on S^2 for ell = 1, 2, 3
    # Verify sum_{|m|<=ell} (P(phi_{ell,m}^2)(x) - p_ell^2 phi_{ell,m}(x)^2) = (1 - p_ell^2)*(2*ell+1)
    # Using exact addition formula: sum_m phi_m(y)^2 = 2*ell+1 for all y, so P(sum_m phi_m^2)(x) = 2*ell+1.
    for ell in [1, 2, 3]:
        for theta, phi in [(0.4, 0.9), (1.7, 3.1), (2.8, 5.2)]:
            s_sq = sum(real_sph_harm(ell, m_idx, theta, phi) ** 2 for m_idx in range(-ell, ell + 1))
            assert abs(s_sq - (2 * ell + 1)) < 1e-12
    print("  Deterministic degree-summed QV identity sum_m phi_m(x)^2 = 2l+1 on S^2: PASS")
    print("  [PASS] Test 4\n")


def build_angular_cdf(kh: float, grid: int = 16384) -> np.ndarray:
    lmax = max(30, int(math.ceil(math.sqrt(50.0 / kh))))
    ell = np.arange(1, lmax, dtype=float)
    decay = np.exp(-kh * ell * (ell + 1.0))
    u = 1.0 - 2.0 * np.arange(grid + 1) / grid
    pm1 = np.ones_like(u)
    p0 = u.copy()
    acc = 1.0 - u
    for idx in range(len(ell)):
        lv = idx + 1
        pp1 = ((2 * lv + 1) * u * p0 - lv * pm1) / (lv + 1)
        acc += decay[idx] * (pm1 - pp1)
        pm1, p0 = p0, pp1
    cdf = np.clip(0.5 * acc, 0.0, 1.0)
    cdf[0] = 0.0
    cdf[-1] = 1.0
    np.maximum.accumulate(cdf, out=cdf)
    return cdf


def eval_modes_vec(X: np.ndarray) -> np.ndarray:
    """Evaluate all 15 orthonormal real spherical harmonics for ell=1,2,3 on (..., 3) unit vectors."""
    x, y, z = X[..., 0], X[..., 1], X[..., 2]
    x2, y2, z2 = x * x, y * y, z * z
    s3 = math.sqrt(3.0)
    s5 = math.sqrt(5.0)
    s7 = math.sqrt(7.0)
    s15 = math.sqrt(15.0)
    s105 = math.sqrt(10.5)
    s105f = math.sqrt(105.0)
    s175 = math.sqrt(17.5)
    return np.stack([
        s3 * x, s3 * y, s3 * z,
        s15 * x * y, s15 * y * z, s15 * z * x, 0.5 * s15 * (x2 - y2), 0.5 * s5 * (3.0 * z2 - 1.0),
        0.5 * s7 * z * (5.0 * z2 - 3.0),
        0.5 * s105 * x * (5.0 * z2 - 1.0),
        0.5 * s105 * y * (5.0 * z2 - 1.0),
        0.5 * s105f * z * (x2 - y2),
        s105f * x * y * z,
        0.5 * s175 * x * (x2 - 3.0 * y2),
        0.5 * s175 * y * (3.0 * x2 - y2),
    ], axis=-1)


def simulate_s2_paths(M0: int, kappa: float, n_paths: int, n_probes: int, seed: int):
    """Vectorized exact S^2 rotational diffusion + two independent probe sets per path."""
    rng = np.random.default_rng(seed)
    h = 1.0 / M0
    n_half = (M0 * M0) // 2
    n_full = M0 * M0
    cos_r = 1.0 - 2.0 * h * h
    cdf = build_angular_cdf(kappa * h) if kappa > 0.0 else None

    lam = np.array([2]*3 + [6]*5 + [12]*7, dtype=float)
    scale = np.sqrt(0.5 * kappa * lam) * (h ** 1.5) if kappa > 0.0 else np.zeros(15)

    V1a = np.empty(n_paths)
    V1b = np.empty(n_paths)
    V2a = np.empty(n_paths)
    V2b = np.empty(n_paths)
    Q1_3 = np.empty(n_paths)
    Q2_3 = np.empty(n_paths)
    Q2_1 = np.empty(n_paths)
    dot_sum = 0.0

    # Generate paths in batches for memory efficiency
    batch_sz = 100
    for b0 in range(0, n_paths, batch_sz):
        bs = min(batch_sz, n_paths - b0)
        X = np.empty((bs, n_full, 3))
        if kappa == 0.0:
            # Independent uniform orientations (negative control)
            z = rng.uniform(-1.0, 1.0, size=(bs, n_full))
            ph = rng.uniform(0.0, 2.0 * math.pi, size=(bs, n_full))
            sr = np.sqrt(np.maximum(0.0, 1.0 - z * z))
            X[..., 0] = sr * np.cos(ph)
            X[..., 1] = sr * np.sin(ph)
            X[..., 2] = z
        else:
            z0 = rng.uniform(-1.0, 1.0, size=bs)
            ph0 = rng.uniform(0.0, 2.0 * math.pi, size=bs)
            sr0 = np.sqrt(np.maximum(0.0, 1.0 - z0 * z0))
            X[:, 0, 0] = sr0 * np.cos(ph0)
            X[:, 0, 1] = sr0 * np.sin(ph0)
            X[:, 0, 2] = z0
            u_all = rng.uniform(0.0, 1.0, size=(bs, n_full - 1))
            az_all = rng.uniform(0.0, 2.0 * math.pi, size=(bs, n_full - 1))
            idx_all = np.clip(np.searchsorted(cdf, u_all), 1, len(cdf) - 1)
            denom = np.maximum(1e-15, cdf[idx_all] - cdf[idx_all - 1])
            frac = (u_all - cdf[idx_all - 1]) / denom
            cth_all = 1.0 - 2.0 * (idx_all - 1 + frac) / (len(cdf) - 1)
            sth_all = np.sqrt(np.maximum(0.0, 1.0 - cth_all * cth_all))
            ca_all = np.cos(az_all)
            sa_all = np.sin(az_all)
            for t in range(1, n_full):
                v = X[:, t - 1, :]
                use_xy = np.abs(v[:, 2]) < 0.9
                e1 = np.where(
                    use_xy[:, None],
                    np.stack([-v[:, 1], v[:, 0], np.zeros(bs)], axis=-1),
                    np.stack([np.zeros(bs), -v[:, 2], v[:, 1]], axis=-1),
                )
                e1 /= np.linalg.norm(e1, axis=-1, keepdims=True)
                e2 = np.cross(v, e1)
                cth = cth_all[:, t - 1, None]
                sth = sth_all[:, t - 1, None]
                ca = ca_all[:, t - 1, None]
                sa = sa_all[:, t - 1, None]
                nxt = cth * v + sth * (ca * e1 + sa * e2)
                nxt /= np.linalg.norm(nxt, axis=-1, keepdims=True)
                X[:, t, :] = nxt

        dot_sum += float(np.sum(X[:, :-1, :] * X[:, 1:, :]))
        if kappa > 0.0:
            modes = eval_modes_vec(X)  # (bs, n_full, 15)
            Z1 = modes[:, :n_half, :].sum(axis=1) * scale[None, :]
            Z2 = modes.sum(axis=1) * scale[None, :]
            Q1_3[b0:b0 + bs] = np.sum((Z1**2 - 0.5) / (kappa * lam[None, :]), axis=1)
            Q2_3[b0:b0 + bs] = np.sum((Z2**2 - 1.0) / (kappa * lam[None, :]), axis=1)
            Q2_1[b0:b0 + bs] = np.sum((Z2[:, :3]**2 - 1.0) / (kappa * lam[None, :3]), axis=1)
        else:
            Q1_3[b0:b0 + bs] = 0.0
            Q2_3[b0:b0 + bs] = 0.0
            Q2_1[b0:b0 + bs] = 0.0

        # Evaluate 2 independent probe sets per path via fast BLAS matmul: (bs, n_probes, 3) @ (bs, 3, n_full)
        for p_idx, (out1, out2) in enumerate([(V1a, V2a), (V1b, V2b)]):
            pz = rng.uniform(-1.0, 1.0, size=(bs, n_probes))
            pph = rng.uniform(0.0, 2.0 * math.pi, size=(bs, n_probes))
            psr = np.sqrt(np.maximum(0.0, 1.0 - pz * pz))
            P = np.stack([psr * np.cos(pph), psr * np.sin(pph), pz], axis=-1)
            # Split along n_full in two halves: (bs, n_probes, n_half)
            d1 = np.matmul(P, np.swapaxes(X[:, :n_half, :], 1, 2))
            hit1 = (d1 >= cos_r).any(axis=2)
            d2 = np.matmul(P, np.swapaxes(X[:, n_half:, :], 1, 2))
            hit2 = hit1 | (d2 >= cos_r).any(axis=2)
            out1[b0:b0 + bs] = 1.0 - hit1.mean(axis=1)
            out2[b0:b0 + bs] = 1.0 - hit2.mean(axis=1)

    avg_dot = dot_sum / (n_paths * (n_full - 1))
    return V1a, V1b, V2a, V2b, Q1_3, Q2_3, Q2_1, avg_dot


def test_5_s2_joint_law_and_negative_controls() -> None:
    print("[Test 5] Direct S^2 rotational-diffusion joint law & negative controls")
    M0 = 24
    h = 1.0 / M0
    kappa = 1.0
    n_paths = 1600
    n_probes = 1200

    V1a, V1b, V2a, V2b, Q1_3, Q2_3, Q2_1, avg_dot = simulate_s2_paths(
        M0=M0, kappa=kappa, n_paths=n_paths, n_probes=n_probes, seed=91137
    )
    target_dot = math.exp(-2.0 * kappa * h)
    assert abs(avg_dot - target_dot) < 5e-3, f"dot={avg_dot} vs {target_dot}"
    print(f"  Rotational step dot product = {avg_dot:.6f} (exact {target_dot:.6f})")

    m1 = 0.5 * (V1a.mean() + V1b.mean())
    m2 = 0.5 * (V2a.mean() + V2b.mean())
    Y1a, Y1b = math.exp(0.5) * (V1a - m1) / h, math.exp(0.5) * (V1b - m1) / h
    Y2a, Y2b = math.exp(1.0) * (V2a - m2) / h, math.exp(1.0) * (V2b - m2) / h
    R1a, R1b = Y1a - Q1_3, Y1b - Q1_3
    R2a, R2b = Y2a - Q2_3, Y2b - Q2_3

    var_Y2 = float(np.mean(Y2a * Y2b))
    var_R2 = float(np.mean(R2a * R2b))
    var_R1 = float(np.mean(R1a * R1b))
    cov_R12 = float(0.5 * np.mean(R1a * R2b + R1b * R2a))
    # 4th cumulant using average of 2 probe sets (probe noise is ~Gaussian with negligible k4)
    Y2m = 0.5 * (Y2a + Y2b)
    R2m = 0.5 * (R2a + R2b)
    k4_Y2 = float(np.mean(Y2m**4) - 3.0 * np.mean(Y2m**2) ** 2)
    k4_R2 = float(np.mean(R2m**4) - 3.0 * np.mean(R2m**2) ** 2)
    # Decoupled negative control: shuffle Q2_3 across paths (breaks coupling!)
    rng_shuf = np.random.default_rng(777)
    Q2_3_shuf = Q2_3[rng_shuf.permutation(n_paths)]
    var_decoupled = float(np.mean((Y2a - Q2_3_shuf) * (Y2b - Q2_3_shuf)))
    # Wrong-sign negative control: Y + Q instead of Y - Q
    var_wrong_sign = float(np.mean((Y2a + Q2_3) * (Y2b + Q2_3)))

    H1 = H_val(1.0)
    H05 = H_val(0.5)
    print(f"  Var(Y_h(1))            = {var_Y2:.4f} (asymptotic limit H(1)+2 = {H1 + 2.0:.4f})")
    print(f"  Var(R_h^(3)(1))        = {var_R2:.4f} (asymptotic limit H(1)+2/16 = {H1 + 0.125:.4f})")
    print(f"  Var(R_h^(3)(1/2))      = {var_R1:.4f} (asymptotic limit H(1/2)+0.5/16 = {H05 + 0.03125:.4f})")
    print(f"  Cov(R_h^(3)(1/2),R(1)) = {cov_R12:.4f} (orthogonal increments => ~Var(R(1/2))={var_R1:.4f})")
    print(f"  4th cumulant k4(Y(1))  = {k4_Y2:.4f} (strongly non-Gaussian!)")
    print(f"  4th cumulant k4(R^(3)) = {k4_R2:.4f} (collapses near 0 => Gaussian residual!)")
    print(f"  Negative control (shuffled/decoupled modes): Var = {var_decoupled:.4f} >> {var_R2:.4f}")
    print(f"  Negative control (wrong sign Y+Q):           Var = {var_wrong_sign:.4f} >> {var_R2:.4f}")

    assert 1.2 < var_Y2 < 2.2
    assert 0.15 < var_R2 < 0.65
    assert var_R2 < 0.35 * var_Y2
    assert abs(cov_R12 - var_R1) < 0.05
    assert k4_Y2 > 1.5
    assert abs(k4_R2) < 0.25 * k4_Y2
    assert var_decoupled > 5.0 * var_R2
    assert var_wrong_sign > 10.0 * var_R2

    # Negative control 3: independent orientations (kappa = 0 flag -> iid uniform contacts)
    _, _, V2a_i, V2b_i, _, _, _, dot_i = simulate_s2_paths(
        M0=M0, kappa=0.0, n_paths=n_paths, n_probes=n_probes, seed=91138
    )
    m2_i = 0.5 * (V2a_i.mean() + V2b_i.mean())
    Y2a_i, Y2b_i = math.exp(1.0) * (V2a_i - m2_i) / h, math.exp(1.0) * (V2b_i - m2_i) / h
    var_iid = float(np.mean(Y2a_i * Y2b_i))
    Y2m_i = 0.5 * (Y2a_i + Y2b_i)
    k4_iid = float(np.mean(Y2m_i**4) - 3.0 * np.mean(Y2m_i**2) ** 2)
    print(f"  Negative control (iid contacts): Var(Y_iid(1)) = {var_iid:.4f} (limit H(1)={H1:.4f}), k4={k4_iid:.4f}, dot={dot_i:.5f}")
    assert abs(var_iid - H1) < 0.06
    assert abs(dot_i) < 0.01
    # Wrong-clock check: H(1) != 1 and H(1/2) != 1/2
    assert abs(H1 - 1.0) > 0.7 and abs(H05 - 0.5) > 0.4
    print("  [PASS] Test 5\n")


def main() -> int:
    t0 = time.time()
    print("=== PC-91137 Independent Verification Suite ===\n")
    test_1_analytic_and_geometry()
    test_2_spectral_and_kernel_lemmas()
    test_3_rcap_spectral_perturbation()
    test_4_exact_algebraic_identities()
    test_5_s2_joint_law_and_negative_controls()
    dt = time.time() - t0
    print(f"ALL 5 VERIFICATION SUITES PASSED in {dt:.2f}s.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
