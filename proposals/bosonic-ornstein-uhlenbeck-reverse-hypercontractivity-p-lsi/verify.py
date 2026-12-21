#!/usr/bin/env python3
"""Numerical checks of the thermal attenuator conventions.

The reverse thermal regression sums the individual spectral jump entries
and compares them with the infinite geometric formulas. The noncommuting
test compares matrix traces, spectral sums and the paired scalar kernel.
The remaining finite cutoffs and numerical searches are diagnostics only.
"""
import math
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq, minimize_scalar


def f_p(beta: float, p: float) -> float:
    """Beigi-Rahimi-Keshari analytic formula (exact for p >= 1)."""
    if abs(p - 1.0) < 1e-12:
        return 0.5 * math.sinh(0.5 * beta)
    phat = p / (p - 1.0)
    return (p * phat / (4.0 * beta)) * math.exp(0.5 * beta) * (1.0 - math.exp(-beta / p)) * (1.0 - math.exp(-beta / phat))


def thermal_rel_ent(beta: float, gamma: float) -> float:
    return math.log((1.0 - math.exp(-gamma)) / (1.0 - math.exp(-beta))) + (beta - gamma) * math.exp(-gamma) / (1.0 - math.exp(-gamma))


def thermal_dirichlet_p(beta: float, p: float, gamma: float) -> float:
    phat = p / (p - 1.0)
    u = beta - gamma
    return (p * phat / (4.0 * (1.0 - math.exp(-gamma)))) * math.exp(-0.5 * beta) * (1.0 - math.exp(u / p)) * (1.0 - math.exp(u / phat))


def thermal_ratio(beta: float, p: float, gamma: float) -> float:
    if abs(gamma - beta) < 1e-9:
        return math.sinh(0.5 * beta)
    return thermal_dirichlet_p(beta, p, gamma) / thermal_rel_ent(beta, gamma)


def check_forward_formula() -> None:
    for beta in (0.5, 1.0, 2.0, 4.0):
        a1 = 0.5 * math.sinh(0.5 * beta)
        a2 = 4.0 * (math.sinh(0.25 * beta) ** 2) / beta
        assert abs(f_p(beta, 1.0 + 1e-7) - a1) < 1e-6
        assert abs(f_p(beta, 2.0) - a2) < 1e-14
        # Exact duality f_p = f_{phat}
        for p in (1.25, 1.7, 3.5):
            phat = p / (p - 1.0)
            assert abs(f_p(beta, p) - f_p(beta, phat)) < 1e-14
            assert f_p(beta, p) >= a2 - 1e-14
    print(
        f"[Check 1] Forward p-LSI benchmark (Beigi-Rahimi-Keshari 2025) at beta=1.0: "
        f"alpha_1={0.5*math.sinh(0.5):.6f}, alpha_2={4*math.sinh(0.25)**2:.6f}, "
        f"duality and p=2 comparison on a finite grid across beta in {{0.5,1,2,4}} (PASS)"
    )


def check_fock_space_verification() -> None:
    N = 36
    beta = 1.0
    n = np.arange(N, dtype=float)
    sig = (1.0 - math.exp(-beta)) * np.exp(-beta * n)
    sig /= sig.sum()
    a = np.diag(np.sqrt(np.arange(1, N, dtype=float)), 1)
    ad = a.T

    # Check invariance L(sigma_beta) = 0 on interior Fock block
    def L_schrod(rho: np.ndarray) -> np.ndarray:
        t1 = 0.5 * (a @ ad @ rho + rho @ a @ ad) - ad @ rho @ a
        t2 = 0.5 * (ad @ a @ rho + rho @ ad @ a) - a @ rho @ ad
        return math.exp(-0.5 * beta) * t1 + math.exp(0.5 * beta) * t2

    inv_res = float(np.linalg.norm(L_schrod(np.diag(sig))[: N - 2, : N - 2]))
    assert inv_res < 1e-13

    # Check the predicted spectral gap 2*sinh(beta/2) on Fock-diagonal subspace F_0
    # (while global spectral gap on off-diagonal quadrature subspace F_{+/-1} is sinh(beta/2))
    L_diag = np.zeros((N, N), dtype=float)
    em = math.exp(-0.5 * beta)
    ep = math.exp(0.5 * beta)
    for k in range(N):
        if k > 0:
            L_diag[k, k] += ep * k
            L_diag[k - 1, k] -= ep * k
        if k < N - 1:
            L_diag[k, k] += em * (k + 1)
            L_diag[k + 1, k] -= em * (k + 1)
    # Symmetrize by sigma^{-1/2} L_diag sigma^{1/2}
    s_half = np.sqrt(sig)
    S_mat = (L_diag * s_half[None, :]) / s_half[:, None]
    eigs_diag = np.sort(np.linalg.eigvalsh(0.5 * (S_mat + S_mat.T)))
    gap_diag_err = abs(eigs_diag[1] - 2.0 * math.sinh(0.5 * beta))
    assert abs(eigs_diag[0]) < 1e-13 and gap_diag_err < 1e-8
    # Check the quadrature eigenvalue sinh(beta/2) directly on L^*(a) = sinh(beta/2) * a (interior block)
    L_star_a = em * (0.5 * (a @ ad @ a + a @ a @ ad) - a @ a @ ad) + ep * (0.5 * (ad @ a @ a + a @ ad @ a) - ad @ a @ a)
    gap_global_err = float(np.linalg.norm((L_star_a - math.sinh(0.5 * beta) * a)[: N - 3, : N - 3]))
    assert gap_global_err < 1e-11, f"gap_global_err={gap_global_err}"

    def dirichlet_matrix(rho: np.ndarray, p: float) -> float:
        phat = p / (p - 1.0)
        vals, vecs = np.linalg.eigh(rho)
        vals = np.maximum(vals, 1e-15)
        vals /= vals.sum()
        r1 = (vecs * (vals ** (1.0 / phat))) @ vecs.T.conj()
        r2 = (vecs * (vals ** (1.0 / p))) @ vecs.T.conj()
        s1 = np.diag(sig ** (1.0 / (2.0 * p)))
        s1m = np.diag(sig ** (-1.0 / (2.0 * p)))
        t1 = np.trace(rho @ a @ ad) - np.trace(r1 @ s1 @ a @ s1m @ r2 @ s1m @ ad @ s1)
        t2 = np.trace(rho @ ad @ a) - np.trace(r1 @ s1 @ ad @ s1m @ r2 @ s1m @ a @ s1)
        return float(np.real((p * phat / 4.0) * (em * t1 + ep * t2)))

    def rel_ent_matrix(rho: np.ndarray) -> float:
        vals = np.linalg.eigvalsh(rho)
        vals = vals[vals > 1e-15]
        return float(np.sum(vals * np.log(vals)) - np.real(np.trace(rho @ np.diag(np.log(sig)))))

    # Check displaced thermal state D(z) sigma_beta D(z)^dag (z = 0.4)
    z = 0.4
    D_op = expm(z * ad - z * a)
    rho_z = D_op @ np.diag(sig) @ D_op.T.conj()
    Dz = rel_ent_matrix(rho_z)
    assert abs(Dz - beta * (z ** 2)) < 1e-10
    max_disp_err = 0.0
    for p in (2.0, 1.5, 0.75, 0.5):
        ratio_num = dirichlet_matrix(rho_z, p) / Dz
        err = abs(ratio_num - f_p(beta, p))
        max_disp_err = max(max_disp_err, err)
    assert max_disp_err < 1e-7, f"Displaced thermal err={max_disp_err}"

    # Check undisplaced thermal state sigma_gamma (gamma = 1.6)
    gamma = 1.6
    r_th = (1.0 - math.exp(-gamma)) * np.exp(-gamma * n)
    r_th /= r_th.sum()
    rho_th = np.diag(r_th)
    max_th_err = 0.0
    for p in (2.0, 0.75, 0.5):
        ratio_num = dirichlet_matrix(rho_th, p) / rel_ent_matrix(rho_th)
        err = abs(ratio_num - thermal_ratio(beta, p, gamma))
        max_th_err = max(max_th_err, err)
    assert max_th_err < 1e-9

    print(
        f"[Check 2] Fock-space matrix calibration (N={N}, beta={beta}): "
        f"||L(sigma)||={inv_res:.2e}, F_0 gap={eigs_diag[1]:.8f} (2*sinh(0.5)={2*math.sinh(0.5):.8f}), "
        f"interior L*(a)=sinh(0.5)*a err={gap_global_err:.2e}, "
        f"displaced-thermal max err vs f_p={max_disp_err:.2e}, "
        f"thermal-state max err vs closed form={max_th_err:.2e} (PASS)"
    )


def check_reverse_range_breakdown() -> None:
    beta = 1.0
    gap_lim = math.sinh(0.5 * beta)

    # Verify gamma -> 0^+ limit equals f_p(beta) and gamma -> beta limit equals sinh(beta/2)
    for p in (0.75, 0.5, 0.25, 0.15):
        assert abs(thermal_ratio(beta, p, 1e-6) - f_p(beta, p)) < 1e-4
        assert abs(thermal_ratio(beta, p, beta - 1e-5) - gap_lim) < 1e-4

    # Numerical crossing p_c(beta) where f_p(beta) = sinh(beta/2)
    p_cross = brentq(lambda p: f_p(beta, p) - gap_lim, 0.1, 0.9)
    assert 0.28 < p_cross < 0.30

    # Search for a trial temperature, without asserting global optimality.
    res = minimize_scalar(lambda g: thermal_ratio(beta, 0.25, g), bounds=(1e-4, 2.0), method="bounded")
    g_star = float(res.x)
    r_star = float(res.fun)
    f_025 = f_p(beta, 0.25)
    assert r_star < gap_lim < f_025
    assert 0.50 < r_star < 0.505 and 0.64 < f_025 < 0.65

    # Also verify at p = 0.35 > p_cross whether gamma -> 0^+ still minimizes R_p (or already detaches!)
    res_35 = minimize_scalar(lambda g: thermal_ratio(beta, 0.35, g), bounds=(1e-4, 2.0), method="bounded")
    f_035 = f_p(beta, 0.35)
    # Check p = 0.10: f_0.10 explodes exponentially while thermal infimum stays <= sinh(beta/2)
    f_010 = f_p(beta, 0.10)
    res_10 = minimize_scalar(lambda g: thermal_ratio(beta, 0.10, g), bounds=(1e-4, 2.0), method="bounded")
    assert f_010 > 30.0 and float(res_10.fun) <= gap_lim + 1e-6

    print(
        f"[Check 3] Failure of analytic continuation f_p(beta) on 0 < p < 1 (beta={beta}): "
        f"crossing f_p=sinh(0.5) at p_c={p_cross:.6f}; "
        f"at p=0.25: trial R_p={r_star:.6f} (gamma={g_star:.4f}) < sinh(0.5)={gap_lim:.6f} < f_p={f_025:.6f}; "
        f"at p=0.35: trial R_p={float(res_35.fun):.6f} vs f_p={f_035:.6f}; "
        f"at p=0.10: trial R_p={float(res_10.fun):.6f} << f_p={f_010:.4f} (PASS)"
    )


def check_anisotropic_negative_control() -> None:
    # From Liu-Wan-Wu (arXiv:2610.06201, Eq. 54): single-mode KMS-symmetric Gaussian QMS
    # with quadrature decay rates (r1, r2) and thermal parameter nu = coth(beta/2) > 1:
    # GNS-symmetric iff r1 = r2; exact CMLSI constant = r1 + r2 - (nu / sqrt(nu^2 - 1)) * |r1 - r2|.
    beta = 1.0
    nu = 1.0 / math.tanh(0.5 * beta)
    # Isotropic (GNS-symmetric): r1 = r2 = sinh(beta/2) -> CMLSI = 2*sinh(beta/2) = 4 * alpha_1
    r_iso = math.sinh(0.5 * beta)
    cmlsi_iso = 2.0 * r_iso
    assert abs(cmlsi_iso-1.04219061)<5e-9
    assert abs(cmlsi_iso - 4.0 * f_p(beta, 1.0)) < 1e-14

    # Anisotropic (non-GNS-symmetric) negative control: r1 = 1.0, r2 = 0.2
    r1, r2 = 1.0, 0.2
    cmlsi_aniso = r1 + r2 - (nu / math.sqrt(nu * nu - 1.0)) * abs(r1 - r2)
    assert cmlsi_aniso < min(2 * r1, 2 * r2)  # strictly reduced below isotropic spectral rate

    # Reverse-hypercontractivity curve for 1/2 < p < q < 1 (Liu-Wan-Wu Remark 5.4):
    # p(t) = (1 + z_q e^{-ct}) / (2 + z_q e^{-ct}), z_q = (2q - 1)/(1 - q) -> strictly decreases to 1/2^+
    q = 0.85
    c = 0.5
    zq = (2.0 * q - 1.0) / (1.0 - q)
    p0 = (1.0 + zq) / (2.0 + zq)
    p_late = (1.0 + zq * math.exp(-c * 20.0)) / (2.0 + zq * math.exp(-c * 20.0))
    assert abs(p0 - q) < 1e-14 and 0.5 < p_late < 0.501

    print(
        f"[Check 4] GNS-symmetric vs anisotropic Gaussian QMS control (beta={beta}, nu={nu:.4f}): "
        f"isotropic CMLSI={cmlsi_iso:.6f} == 4*alpha_1; "
        f"anisotropic (r1=1.0, r2=0.2) CMLSI={cmlsi_aniso:.6f} < 2*min(r1,r2)=0.4; "
        f"Liu-Wan-Wu reverse curve stalls at p -> 1/2^+ (p(20)={p_late:.6f}) (PASS)"
    )


def check_jump_order() -> None:
    from decimal import Decimal as D, localcontext
    with localcontext() as ctx:
        ctx.prec = 70
        beta, p = D(1), D('0.25')
        h = p / (p - 1)
        t = int(1 / p)
        em, ep = (-beta / 2).exp(), (beta / 2).exp()
        for gamma in [beta, D('0.8')]:
            r = (-gamma).exp()
            ng = r / (1 - r)
            # Sum transitions i <-> i+1 of the infinite Gibbs distribution.
            # The omitted positive tail relative to either closed sum is
            # r**M * (1 + M*(1-r)), from differentiating the geometric tail.
            M = 220
            assert r**M * (1 + M * (1 - r)) < D('1e-72')
            ja = jd = D(0)
            for i in range(M):
                ri = (1 - r) * r**i
                rj = ri * r
                ja += (i + 1) * ri**(1 - t) * rj**t
                jd += (i + 1) * rj**(1 - t) * ri**t
            assert abs(ja - (ng + 1) * (-gamma/p).exp()) < D('1e-64')
            assert abs(jd - ng * (gamma/p).exp()) < D('1e-64')

            def energy(a_jump, ad_jump):
                return p*h/4 * (em*(ng+1-(beta/p).exp()*a_jump)
                                + ep*(ng-(-beta/p).exp()*ad_jump))

            u = beta - gamma
            closed = p*h*em*(1-(u/p).exp())*(1-(u/h).exp())/(4*(1-r))
            e = energy(ja, jd)
            assert abs(e - closed) < D('1e-64')
            assert abs(float(e) - thermal_dirichlet_p(float(beta),float(p),float(gamma))) < 1e-14
            if gamma == beta:
                assert closed == 0 and abs(e) < D('1e-64')
                assert abs(energy(jd, ja)) > 1  # transposed convention fails
                print('[Check 5a] E_p(sigma_beta)=0, direct sum residual < 1e-64, transposed jumps rejected (PASS)')
            else:
                entropy = ((1-r)/(1-(-beta).exp())).ln() + u*ng
                ratio = e/entropy
                assert abs(ratio - D('0.5024945979215522209190887')) < D('1e-25')
                print(f'[Check 5b] beta=1 p=1/4 gamma=0.8 E={e:.15f} D={entropy:.15f} ratio={ratio:.15f} (PASS)')

    # A finite non-diagonal input. Use a @ ad and ad @ a directly so that
    # the truncated top state never relies on the infinite CCR.
    U = np.fft.fft(np.eye(4), axis=0)/2
    r = np.array([.42, .29, .18, .11])
    a = np.diag(np.sqrt(np.arange(1., 4.)), 1)
    ad = a.conj().T
    rho = U @ np.diag(r) @ U.conj().T
    X = math.exp(-.5)*r[:,None]
    Y = math.exp(.5)*r[None,:]
    weights = abs(U.conj().T @ a @ U)**2
    def kernel(t):
        return (X**(1-t)*Y**t + Y**(1-t)*X**t-X-Y)/(4*t*(t-1))
    for t in [1.25, 2., 4.]:
        V = U @ np.diag(r**(1-t)) @ U.conj().T
        W = U @ np.diag(r**t) @ U.conj().T
        def jump(b):
            direct = np.trace(V @ b @ W @ b.conj().T)
            spectral = np.sum(r[:,None]**(1-t)*r[None,:]**t * abs(U.conj().T @ b @ U)**2)
            assert abs(direct-spectral) < 1e-11
            return direct
        tr = (math.exp(-.5)*(np.trace(rho @ a @ ad)-math.exp(t)*jump(a))
              +math.exp(.5)*(np.trace(rho @ ad @ a)-math.exp(-t)*jump(ad)))/(4*t*(1-t))
        assert abs(tr - np.sum(weights*kernel(t))) < 1e-10
        for s in [1.1, 1.5, 2., 4.]:
            assert np.all(kernel(t) + 1e-12 >= kernel(1/s))
    print('[Check 5c] Noncommuting trace and spectral sum agree with paired coefficients, 12 forward comparisons (PASS)')


def main() -> None:
    check_forward_formula()
    check_fock_space_verification()
    check_reverse_range_breakdown()
    check_anisotropic_negative_control()
    check_jump_order()
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
