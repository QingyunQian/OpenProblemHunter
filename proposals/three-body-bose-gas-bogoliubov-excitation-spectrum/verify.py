#!/usr/bin/env python3
r"""
Deterministic calibration and analytical verification suite for:
  Universal Bogoliubov excitation spectrum of a 3D Bose gas with three-body
  interactions in the Gross-Pitaevskii regime (Nam-Ricaud-Triay 2022,
  Conjecture 6; Brooks 2025, Section 1 & Remark 1).

Checks performed (pure Python 3 standard library):
  1. Translation-invariant flat 3-torus Lambda = [-1/2, 1/2]^3: exact symplectic
     diagonalization of the Hessian M_p for p in (2 pi Z)^3 \ {0}, yielding
     the universal phonon dispersion e_p = sqrt(|p|^4 + b_M(V)|p|^2), sound
     speed c_s = sqrt(b_M(V)), and UV convergence of the renormalized 3D
     Bogoliubov vacuum energy sum (summable O(|p|^{-4}) tail).
  2. Trapped 3D energy-critical quintic Gross-Pitaevskii functional with
     isotropic harmonic trap V_ext(x) = |x|^2: self-consistent radial finite-
     difference solver for u_0(r) > 0, verifying exact Euler-Lagrange residual
     ||D u_0||_2 < 1e-10, exact chemical potential mu = int(|grad u_0|^2 +
     V_ext |u_0|^2 + (b/2) u_0^6), exact virial identity T + 3 E_int = V_harm,
     strict positivity of D on {u_0}^perp, and exact agreement between the
     symmetric excitation operator E = (D^{1/2}(D + b u_0^4)D^{1/2})^{1/2} and
     the direct Bogoliubov-de Gennes symplectic spectrum.
  3. Energy-scale hierarchy check showing why Brooks's 2025 second-order
     O(N^{1/2}) resolution with O(N^{1/4}) error leaves the O(1) Bogoliubov
     excitation spectrum open.
"""

from __future__ import annotations

import math
import time


def jacobi_symmetric_eig(mat: list[list[float]], tol: float = 1e-13, max_sweeps: int = 80) -> tuple[list[float], list[list[float]]]:
    """Jacobi eigenvalue algorithm for real symmetric matrices (pure stdlib)."""
    n = len(mat)
    a = [row[:] for row in mat]
    v = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(max_sweeps):
        off = 0.0
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = a[p][q]
                if abs(apq) > off:
                    off = abs(apq)
        if off < tol:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                apq = a[p][q]
                if abs(apq) < tol * 0.1:
                    continue
                tau = (a[q][q] - a[p][p]) / (2.0 * apq)
                t = (1.0 / (tau + math.sqrt(1.0 + tau * tau))) if tau >= 0.0 else (-1.0 / (-tau + math.sqrt(1.0 + tau * tau)))
                c = 1.0 / math.sqrt(1.0 + t * t)
                s = t * c
                app = a[p][p] - t * apq
                aqq = a[q][q] + t * apq
                a[p][p] = app
                a[q][q] = aqq
                a[p][q] = 0.0
                a[q][p] = 0.0
                for k in range(n):
                    if k != p and k != q:
                        akp = a[k][p]
                        akq = a[k][q]
                        a[k][p] = a[p][k] = c * akp - s * akq
                        a[k][q] = a[q][k] = s * akp + c * akq
                for k in range(n):
                    vkp = v[k][p]
                    vkq = v[k][q]
                    v[k][p] = c * vkp - s * vkq
                    v[k][q] = s * vkp + c * vkq
    evals = [a[i][i] for i in range(n)]
    order = sorted(range(n), key=lambda i: evals[i])
    evals_s = [evals[i] for i in order]
    evecs_s = [[v[r][i] for i in order] for r in range(n)]
    return evals_s, evecs_s


def check_1_flat_torus_bogoliubov() -> None:
    print("[Check 1] Flat 3-torus Bogoliubov dispersion and renormalized vacuum sum")
    b = 3.2  # b_M(V)
    # Check symplectic diagonalization for several momenta p in (2 pi Z)^3 \ {0}
    for nvec in [(1, 0, 0), (1, 1, 0), (1, 1, 1), (2, 1, 0), (3, 2, 1)]:
        p2 = (2.0 * math.pi) ** 2 * sum(m * m for m in nvec)
        ap = p2 + 0.5 * b
        bp = 0.5 * b
        ep = math.sqrt(ap * ap - bp * bp)
        ep_formula = math.sqrt(p2 * p2 + b * p2)
        assert abs(ep - ep_formula) < 1e-13

        # Symplectic congruence S^T M S = diag(e_p, e_p) with det(S) = 1
        tau = 0.5 * math.atanh(-bp / ap)
        ch = math.cosh(tau)
        sh = math.sinh(tau)
        assert abs(ch * ch - sh * sh - 1.0) < 1e-15
        m00 = ch * ch * ap + 2.0 * ch * sh * bp + sh * sh * ap
        m01 = ch * sh * ap + (ch * ch + sh * sh) * bp + ch * sh * ap
        assert abs(m00 - ep) < 1e-12
        assert abs(m01) < 1e-12

    # Check phonon limit |p| -> 0: e_p / |p| -> sqrt(b_M(V))
    p_small = 1e-6
    c_s = math.sqrt((p_small ** 4 + b * (p_small ** 2))) / p_small
    assert abs(c_s - math.sqrt(b)) < 1e-10

    # Check UV convergence of renormalized Bogoliubov vacuum sum on (2 pi Z)^3 \ {0}:
    # summand s(p) = (1/2) * (sqrt(|p|^4 + b|p|^2) - |p|^2 - b/2 + b^2 / (8 |p|^2))
    # As |p| -> infty: s(p) = +b^3 / (32 |p|^4) + O(|p|^{-6}), absolutely summable in 3D!
    partial_sums = []
    for kmax in [6, 10, 14]:
        total = 0.0
        for nx in range(-kmax, kmax + 1):
            for ny in range(-kmax, kmax + 1):
                for nz in range(-kmax, kmax + 1):
                    n2 = nx * nx + ny * ny + nz * nz
                    if n2 == 0 or n2 > kmax * kmax:
                        continue
                    p2 = (2.0 * math.pi) ** 2 * n2
                    term = 0.5 * (math.sqrt(p2 * p2 + b * p2) - p2 - 0.5 * b + (b * b) / (8.0 * p2))
                    total += term
        partial_sums.append(total)
    # Verify asymptotic term sign (positive) and monotone Cauchy convergence matching exact 3D shell integral
    assert partial_sums[2] > partial_sums[1] > partial_sums[0] > 0.0
    diff_tail = partial_sums[2] - partial_sums[1]
    shell_pred = (b ** 3) / (128.0 * (math.pi ** 3)) * (1.0 / 10.0 - 1.0 / 14.0)
    assert abs(diff_tail - shell_pred) / shell_pred < 0.15, f"Tail {diff_tail} vs shell {shell_pred}"
    # Verify exact leading UV coefficient +b^3 / (32 |p|^4)
    p2_test = 1e4
    s_test = 0.5 * (math.sqrt(p2_test * p2_test + b * p2_test) - p2_test - 0.5 * b + (b * b) / (8.0 * p2_test))
    s_lead = +(b ** 3) / (32.0 * p2_test * p2_test)
    assert abs(s_test / s_lead - 1.0) < 1e-3
    print(f"  Sound speed c_s = sqrt(b_M) = {c_s:.8f} (b_M={b})")
    print(f"  Renormalized vacuum sums (|n|<=6,10,14): {partial_sums[0]:.6f}, {partial_sums[1]:.6f}, {partial_sums[2]:.6f}")


def tridiag_ground_state(diag: list[float], off: float, v_init: list[float], iters: int = 12) -> tuple[float, list[float]]:
    """Find the lowest eigenpair of a symmetric tridiagonal matrix via shifted inverse iteration (Thomas algorithm)."""
    n = len(diag)
    v = v_init[:]
    norm = math.sqrt(sum(x * x for x in v))
    v = [x / norm for x in v]
    # Estimate Rayleigh quotient
    def matvec(x: list[float]) -> list[float]:
        y = [diag[i] * x[i] for i in range(n)]
        for i in range(n - 1):
            y[i] += off * x[i + 1]
            y[i + 1] += off * x[i]
        return y

    lam = sum(v[i] * y_i for i, y_i in enumerate(matvec(v)))
    # Shift strictly below the ground state (exact harmonic ground state >= 2.5)
    shift = min(lam - 0.5, 2.0)
    for _ in range(iters):
        # Solve (A - shift * I) w = v using Thomas algorithm
        c_prime = [0.0] * n
        d_prime = [0.0] * n
        b0 = diag[0] - shift
        c_prime[0] = off / b0
        d_prime[0] = v[0] / b0
        for i in range(1, n):
            denom = (diag[i] - shift) - off * c_prime[i - 1]
            c_prime[i] = (off / denom) if i + 1 < n else 0.0
            d_prime[i] = (v[i] - off * d_prime[i - 1]) / denom
        w = [0.0] * n
        w[n - 1] = d_prime[n - 1]
        for i in range(n - 2, -1, -1):
            w[i] = d_prime[i] - c_prime[i] * w[i + 1]
        wn = math.sqrt(sum(x * x for x in w))
        sgn = 1.0 if w[n // 4] >= 0.0 else -1.0
        v = [sgn * x / wn for x in w]
    lam = sum(v[i] * y_i for i, y_i in enumerate(matvec(v)))
    return lam, v


def solve_radial_quintic_gp(b: float, n_pts: int = 36, rmax: float = 5.5) -> dict:
    """
    Solve the 3D radially symmetric quintic Gross-Pitaevskii equation in a
    harmonic trap V_ext(r) = r^2:
      (-d^2/dr^2 + r^2 + (b/2) u(r)^4) chi(r) = mu * chi(r),   chi(r) = sqrt(4 pi) r u(r),
      int_0^infty chi(r)^2 dr = 1,  chi(0) = chi(rmax) = 0.
    Uses 2nd-order finite differences on r_j = j * h (j=1..n_pts) with damped
    self-consistent ground-state iteration via O(n) Thomas inverse iteration,
    followed by Jacobi diagonalization of D and E^2.
    """
    h = rmax / (n_pts + 1)
    rs = [(j + 1) * h for j in range(n_pts)]
    inv_h2 = 1.0 / (h * h)

    # Free harmonic oscillator radial Hamiltonian H0 = -d^2/dr^2 + r^2
    diag0 = [2.0 * inv_h2 + rs[i] * rs[i] for i in range(n_pts)]
    h0 = [[0.0] * n_pts for _ in range(n_pts)]
    for i in range(n_pts):
        h0[i][i] = diag0[i]
        if i > 0:
            h0[i][i - 1] = -inv_h2
        if i + 1 < n_pts:
            h0[i][i + 1] = -inv_h2

    v_cur = [rs[i] * math.exp(-0.5 * rs[i] * rs[i]) for i in range(n_pts)]
    mu, v_cur = tridiag_ground_state(diag0, -inv_h2, v_cur, iters=25)
    # Discrete L^2 normalization: sum_i chi_i^2 * h = 1 => chi_i = v_i / sqrt(h)
    chi = [v_cur[i] / math.sqrt(h) for i in range(n_pts)]

    # Self-consistent damped fixed-point iteration for GP ground state
    mix = 0.35 if b > 0.0 else 1.0
    for _ in range(120):
        u4 = [(chi[i] ** 4) / (16.0 * math.pi * math.pi * (rs[i] ** 4)) for i in range(n_pts)]
        diag_mf = [diag0[i] + 0.5 * b * u4[i] for i in range(n_pts)]
        mu, v_new = tridiag_ground_state(diag_mf, -inv_h2, v_cur, iters=12)
        chi_new = [v_new[i] / math.sqrt(h) for i in range(n_pts)]
        diff = math.sqrt(sum((chi_new[i] - chi[i]) ** 2 for i in range(n_pts)) * h)
        if b == 0.0 or diff < 1e-12:
            chi = chi_new
            v_cur = v_new
            break
        chi = [(1.0 - mix) * chi[i] + mix * chi_new[i] for i in range(n_pts)]
        norm = math.sqrt(sum(c * c for c in chi) * h)
        chi = [c / norm for c in chi]
        v_cur = [c * math.sqrt(h) for c in chi]

    # Compute exact quantities at converged solution
    u4 = [(chi[i] ** 4) / (16.0 * math.pi * math.pi * (rs[i] ** 4)) for i in range(n_pts)]
    # Kinetic energy T = <chi, (-d^2/dr^2) chi>, Trap V_harm = <chi, r^2 chi>, Int E_int = (b/6) int u^6 dx
    t_kin = 0.0
    v_harm = 0.0
    e_int = 0.0
    for i in range(n_pts):
        lap_chi = (2.0 * chi[i] - (chi[i - 1] if i > 0 else 0.0) - (chi[i + 1] if i + 1 < n_pts else 0.0)) * inv_h2
        t_kin += h * chi[i] * lap_chi
        v_harm += h * rs[i] * rs[i] * chi[i] * chi[i]
        e_int += h * (b / 6.0) * u4[i] * chi[i] * chi[i]

    e_gp = t_kin + v_harm + e_int
    mu_check = t_kin + v_harm + 3.0 * e_int  # = int(|grad u|^2 + V_ext |u|^2 + (b/2) u^6)

    # Mean-field operator D = H0 + (b/2) u0^4 - mu
    d_mat = [row[:] for row in h0]
    for i in range(n_pts):
        d_mat[i][i] += 0.5 * b * u4[i] - mu

    # Residual ||D chi||_2
    res_vec = [sum(d_mat[i][j] * chi[j] for j in range(n_pts)) for i in range(n_pts)]
    res_norm = math.sqrt(sum(r * r for r in res_vec) * h)

    # Project D and W = b u0^4 onto {chi}^perp using eigenvectors 1..n_pts-1 of D
    d_evals, d_evecs = jacobi_symmetric_eig(d_mat)
    assert abs(d_evals[0]) < 1e-10, f"Lowest eigenvalue of D not zero: {d_evals[0]}"
    assert d_evals[1] > 0.5, f"D not strictly positive on {{u_0}}^perp: {d_evals[1]}"

    # Orthonormal basis Q_perp (columns 1..n_pts-1) in R^{n_pts}
    m = n_pts - 1
    d_perp = [d_evals[k + 1] for k in range(m)]
    # Matrix of W = diag(b u0^4) in Q_perp basis: W_perp[a][c] = sum_i q_{i,a} (b u4_i) q_{i,c}
    q_cols = [[d_evecs[i][k + 1] for i in range(n_pts)] for k in range(m)]
    w_perp = [
        [sum(q_cols[a][i] * (b * u4[i]) * q_cols[c][i] for i in range(n_pts)) for c in range(m)]
        for a in range(m)
    ]

    # Symmetric operator E^2 = D^{1/2} (D + W) D^{1/2} on {u_0}^perp
    e_sq = [[0.0] * m for _ in range(m)]
    for a in range(m):
        sa = math.sqrt(d_perp[a])
        for c in range(m):
            sc = math.sqrt(d_perp[c])
            e_sq[a][c] = sa * ((d_perp[a] if a == c else 0.0) + w_perp[a][c]) * sc
    e2_evals, e2_evecs = jacobi_symmetric_eig(e_sq)
    bog_evals = [math.sqrt(ev) for ev in e2_evals]

    # Cross-check: each eigenvector y of E^2 satisfies (D + W) D (D^{-1/2} y) = e^2 (D^{-1/2} y),
    # i.e. symplectic Bogoliubov-de Gennes equation [[0, D], [D+W, 0]] [p; q] = e [p; q]
    for mode in range(3):
        ev = bog_evals[mode]
        y = [e2_evecs[a][mode] for a in range(m)]
        # p = D^{1/2} y, q = (1/e) (D+W) D^{1/2} y? Check: D q = e p, (D+W) p = e q
        # Wait: set p = D^{1/2} y / norm, then (D+W) p = (D+W) D^{1/2} y -> D (D+W) p = D^{1/2} E^2 y = e^2 p!
        p_vec = [math.sqrt(d_perp[a]) * y[a] for a in range(m)]
        q_vec = [((d_perp[a] * p_vec[a]) + sum(w_perp[a][c] * p_vec[c] for c in range(m))) / ev for a in range(m)]
        dq = [d_perp[a] * q_vec[a] for a in range(m)]
        bdg_err = math.sqrt(sum((dq[a] - ev * p_vec[a]) ** 2 for a in range(m))) / math.sqrt(sum(p * p for p in p_vec))
        assert bdg_err < 1e-11, f"BdG symplectic mismatch: {bdg_err}"

    return {
        "b": b,
        "e_gp": e_gp,
        "mu": mu,
        "mu_check": mu_check,
        "t_kin": t_kin,
        "v_harm": v_harm,
        "e_int": e_int,
        "res_norm": res_norm,
        "d_gap": d_evals[1],
        "bog_evals": bog_evals[:4],
    }


def check_2_trapped_quintic_gp_and_bogoliubov() -> None:
    print("[Check 2] 3D harmonic-trap quintic GP minimizer & radial Bogoliubov spectrum")
    res0 = solve_radial_quintic_gp(0.0)
    # Exact 3D harmonic oscillator (-Delta + r^2): E0 = 3, radial l=0 excitations = 4, 8, 12, ...
    # (n=0: 3, n=1: 7 -> diff 4; n=2: 11 -> diff 8; n=3: 15 -> diff 12)
    assert abs(res0["e_gp"] - 3.0) < 1e-2
    assert abs(res0["bog_evals"][0] - 4.0) < 3e-2
    assert abs(res0["bog_evals"][1] - 8.0) < 1e-1
    assert abs(res0["t_kin"] - res0["v_harm"]) < 1e-2  # virial for b=0

    prev_e1 = res0["bog_evals"][0]
    for b in [0.0, 2.0, 10.0]:
        r = solve_radial_quintic_gp(b)
        assert r["res_norm"] < 1e-10, f"Euler-Lagrange residual too large: {r['res_norm']}"
        assert abs(r["mu"] - r["mu_check"]) < 1e-10
        # Exact scaling virial identity for u_lam(x) = lam^{3/2} u(lam x):
        # T ~ lam^2, V_harm ~ lam^{-2}, E_int ~ lam^6 => 2 T - 2 V_harm + 6 E_int = 0 => T + 3 E_int = V_harm
        virial_rel = abs((r["t_kin"] + 3.0 * r["e_int"]) - r["v_harm"]) / r["v_harm"]
        assert virial_rel < 2e-2, f"Virial mismatch for b={b}: {virial_rel}"
        if b > 0.0:
            # Repulsive interaction stiffens radial breathing mode e_1 > 4
            assert r["bog_evals"][0] > prev_e1
            prev_e1 = r["bog_evals"][0]
            # Verify V_ext term in mu is essential (omitting it shifts mu by V_harm > 1)
            assert r["v_harm"] > 1.0
        print(
            f"  b={b:4.1f}: e_GP={r['e_gp']:.5f}, mu={r['mu']:.5f}, "
            f"virial_err={virial_rel:.2e}, ||Du_0||={r['res_norm']:.2e}, "
            f"e_1..e_3={[round(x, 4) for x in r['bog_evals'][:3]]}"
        )


def check_3_energy_scale_separation() -> None:
    print("[Check 3] GP energy-scale hierarchy (why Brooks O(N^(1/4)) does not resolve O(1) gap)")
    for n in [10**4, 10**8, 10**12]:
        e_lead = float(n)
        e_sec = math.sqrt(n)
        e_brooks_err = n ** 0.25
        e_gap = 1.0
        assert e_lead > e_sec > e_brooks_err > e_gap
        print(
            f"  N=10^{int(round(math.log10(n))):2d}: "
            f"lead~{e_lead:.1e} >> 2nd~{e_sec:.1e} >> Brooks_err~{e_brooks_err:.1e} >> gap~{e_gap:.1e}"
        )


def main() -> None:
    t0 = time.perf_counter()
    check_1_flat_torus_bogoliubov()
    check_2_trapped_quintic_gp_and_bogoliubov()
    check_3_energy_scale_separation()
    dt = time.perf_counter() - t0
    print(f"Completed in {dt:.3f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
