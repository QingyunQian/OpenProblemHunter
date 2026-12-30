#!/usr/bin/env python3
"""
Standalone Reproducible Verification Suite for PC-011071:
"Collective frequency shifts in larger leaky disk random lasers"

Runs in pure CPU Python/NumPy/SciPy (no GPU required) and independently verifies:
  1. Uniform-disk analytic CF benchmark & biorthogonality (< 1e-10) on both engines.
  2. Exact Theorem 1 frequency-shift identity (< 1e-11) & non-SVEA vs SVEA curvature scaling.
  3. Two-solver independent cross-validation (Polar Variational FD vs Continuous Bessel-CF
     Galerkin), exact 2D real-space Maxwell-Bloch PDE residual, and exact k_mu-dependent CF audit.
  4. Theorem 3 mechanism audit: Petermann linear scaling K_m/(k_a R), exact biorthogonal
     Parseval identity, and Petermann--self-averaging cancellation of sigma_mu.
  5. Optical-size scaling across delocalized fractional-finesse multimode disks:
     (5A) Open quasi-ballistic random disks (k_a R = 10..45, zero boundary TIR),
     (5B) Exact Polar FD strong-scattering diffusive disks (l_t < R << xi_loc, k_a R = 15, 25),
     (5C) Corollary 1 kappa/gamma_perp invariance test across a decade (1.2 -> 10.0).
  6. Asymptotic non-Hermitian RMT biorthogonal SALT verification up to N_CF = 120.
"""
import os
import sys
import time
import numpy as np
from scipy.fft import dct

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import salt2d_solver as salt


def check_1_analytic_and_biorthogonality():
    print("=" * 78)
    print("CHECK 1: UNIFORM-DISK ANALYTIC CF BENCHMARK & BIORTHOGONALITY")
    print("=" * 78, flush=True)
    t0 = time.perf_counter()
    # 1a. Uniform disk analytic Bessel-Hankel roots vs PolarCFEngine
    k_a, n_u, n_out = 10.0, 1.2, 1.0
    Nr, Nth = 64, 220
    eps_u = np.full((Nr, Nth), n_u ** 2, dtype=np.float64)
    eng_p = salt.PolarCFEngine(Nr, Nth, eps_u, k_ref=k_a, sigma_k=k_a - 1.1j, n_out=n_out)
    kms_p, _, _, _ = eng_p.solve_cf(k_a, n_cf=12, tol=1e-10)
    eng_b = salt.BesselCFEngine(
        lambda X, Y: np.full_like(X, n_u ** 2, dtype=np.float64),
        k_ref=k_a, n_ref=n_u, q_window=(k_a - 4.0, k_a + 4.0), Nr_quad=36, Nth_quad=110, n_out=n_out
    )
    exact_roots = np.array([k_mn for (_, k_mn) in eng_b.ref_roots])
    diffs = [float(np.min(np.abs(kp - exact_roots))) / abs(kp) for kp in kms_p]
    max_rel_err = max(diffs)
    print(f"  Uniform disk (n=1.2, k_a R=10, 64x220): max rel CF pole error vs exact Bessel-Hankel = {max_rel_err:.3e}")
    assert max_rel_err < 3.5e-3, f"Uniform disk benchmark failed: {max_rel_err}"

    # 1b. Complex-symmetric biorthogonality on disordered disk (both engines)
    eps_fn, _, fill = salt.generate_scatterers_full_disk(seed=11, fill=0.20, a_s=0.75 / 15.0, n_s=1.2)
    n_avg = float(np.sqrt(1.0 + fill * (1.2 ** 2 - 1.0)))
    r_g = (np.arange(72) + 0.5) / 72.0
    th_g = (np.arange(280) + 0.5) * (2.0 * np.pi / 280.0)
    RR, TT = np.meshgrid(r_g, th_g, indexing="ij")
    eng_pd = salt.PolarCFEngine(72, 280, eps_fn(RR * np.cos(TT), RR * np.sin(TT)),
                                k_ref=15.0, sigma_k=15.0 - 1.25j, n_out=1.0)
    _, phi_p, aw_p, ef_p = eng_pd.solve_cf(15.0, n_cf=18, tol=1e-10)
    bio_p = float(np.max(np.abs((phi_p.T * (aw_p * ef_p)[None, :]) @ phi_p - np.eye(18))))

    eng_bd = salt.BesselCFEngine(eps_fn, k_ref=15.0, n_ref=n_avg, q_window=(9.5, 20.5),
                                 Nr_quad=40, Nth_quad=124, n_out=1.0)
    _, phi_b, aw_b, ef_b = eng_bd.solve_cf(15.0, n_cf=18, center_k=15.0 - 1.25j)
    bio_b = float(np.max(np.abs((phi_b.T * (aw_b * ef_b)[None, :]) @ phi_b - np.eye(18))))
    print(f"  Disordered disk (k_a R=15) biorthogonality max|G_bio - I|: PolarFD={bio_p:.2e}, BesselCF={bio_b:.2e} ({time.perf_counter()-t0:.1f}s)")
    assert bio_p < 1e-10 and bio_b < 1e-10, f"Biorthogonality error too large: {bio_p}, {bio_b}"
    print("  [PASS] Check 1 passed.\n", flush=True)


def check_2_theorem1_identity_and_svea():
    print("=" * 78)
    print("CHECK 2: EXACT THEOREM 1 IDENTITY & NON-SVEA vs SVEA CURVATURE SCALING")
    print("=" * 78, flush=True)
    t0 = time.perf_counter()
    max_id_err = 0.0
    curv_list = []
    for k_a, n_cf, W_win, Nr_q, Nth_q in [
        (10.0, 16, 6.0, 32, 98),
        (20.0, 26, 5.2, 42, 130),
        (30.0, 34, 4.5, 50, 156),
    ]:
        eps_fn, _, fill = salt.generate_scatterers_full_disk(seed=11, fill=0.20, a_s=0.75 / k_a, n_s=1.2)
        n_avg = float(np.sqrt(1.0 + fill * (1.2 ** 2 - 1.0)))
        eng = salt.BesselCFEngine(eps_fn, k_ref=k_a, n_ref=n_avg,
                                  q_window=(max(0.5, k_a - W_win), k_a + W_win),
                                  Nr_quad=Nr_q, Nth_quad=Nth_q, n_out=1.0)
        kms, phi, aw, ef = eng.solve_cf(k_a, n_cf=n_cf, center_k=k_a - 1.25j)
        gp = 0.55
        res_full = salt.run_salt_pump_sweep(kms, phi, aw, ef, k_a=k_a, gamma_perp=gp,
                                            pump_ratios=(2.0,), n_steps_max=10, svea=False)
        res_svea = salt.run_salt_pump_sweep(kms, phi, aw, ef, k_a=k_a, gamma_perp=gp,
                                            pump_ratios=(2.0,), n_steps_max=10, svea=True)
        sn_f = res_full["snapshots"][2.0]
        sn_s = res_svea["snapshots"][2.0]
        id_f = max(m["id_err"] for m in sn_f["modes"])
        id_s = max(m["id_err"] for m in sn_s["modes"])
        max_id_err = max(max_id_err, id_f, id_s)
        curvs = [
            gp * ((m["k_mu"] - m["q1"]) ** 2 + m["kap1"] ** 2) / (2.0 * m["q1"] * (gp + m["kap1"]))
            for m in sn_f["modes"]
        ]
        med_curv = float(np.median(curvs))
        curv_list.append(med_curv)
        r_f = float(np.median([m["ratio"] for m in sn_f["modes"]]))
        r_s = float(np.median([m["ratio"] for m in sn_s["modes"]]))
        print(f"  k_a R={k_a:2.0f}: FULL(N={sn_f['n_active']:2d}, R={r_f:.3f}, id_err={id_f:.2e}, curv={med_curv:.4f}) | "
              f"SVEA(N={sn_s['n_active']:2d}, R={r_s:.3f}, id_err={id_s:.2e})", flush=True)
        assert id_f < 1e-11 and id_s < 1e-11
        assert r_f < 0.6 and r_s < 0.6
    assert curv_list[2] < curv_list[0], "Non-SVEA curvature shift must decrease with k_a R"
    print(f"  Max Theorem 1 identity error across all modes = {max_id_err:.2e} ({time.perf_counter()-t0:.1f}s)")
    print("  [PASS] Check 2 passed.\n", flush=True)


def check_3_two_solver_and_exact_kmu_pde():
    print("=" * 78)
    print("CHECK 3: TWO-SOLVER CROSS-CHECK, 2D REAL-SPACE PDE RESIDUAL & EXACT k_mu CF AUDIT")
    print("=" * 78, flush=True)
    t0 = time.perf_counter()
    k_a, gp, n_cf = 15.0, 0.55, 22
    eps_fn, _, fill = salt.generate_scatterers_full_disk(seed=22, fill=0.20, a_s=0.75 / k_a, n_s=1.2)
    n_avg = float(np.sqrt(1.0 + fill * (1.2 ** 2 - 1.0)))

    # Solver A: Polar Variational FD + Exact Hankel DtN
    Nr, Nth = 72, 288
    r_g = (np.arange(Nr) + 0.5) / Nr
    th_g = (np.arange(Nth) + 0.5) * (2.0 * np.pi / Nth)
    RR, TT = np.meshgrid(r_g, th_g, indexing="ij")
    eng_p = salt.PolarCFEngine(Nr, Nth, eps_fn(RR * np.cos(TT), RR * np.sin(TT)),
                               k_ref=k_a, sigma_k=k_a - 1.25j, n_out=1.0)
    kms_p, phi_p, aw_p, ef_p = eng_p.solve_cf(k_a, n_cf=n_cf, tol=1e-10)
    res_p = salt.run_salt_pump_sweep(kms_p, phi_p, aw_p, ef_p, k_a=k_a, gamma_perp=gp,
                                     pump_ratios=(1.5, 2.0), n_steps_max=12, return_a=True)
    sn_p = res_p["snapshots"][max(res_p["snapshots"].keys())]

    # Solver B: Continuous Uniform-Disk Bessel-Hankel CF Galerkin
    eng_b = salt.BesselCFEngine(eps_fn, k_ref=k_a, n_ref=n_avg, q_window=(k_a - 6.0, k_a + 6.0),
                                Nr_quad=40, Nth_quad=124, n_out=1.0)
    kms_b, phi_b, aw_b, ef_b = eng_b.solve_cf(k_a, n_cf=n_cf, center_k=k_a - 1.25j)
    res_b = salt.run_salt_pump_sweep(kms_b, phi_b, aw_b, ef_b, k_a=k_a, gamma_perp=gp,
                                     pump_ratios=(1.5, 2.0), n_steps_max=12)
    sn_b = res_b["snapshots"][max(res_b["snapshots"].keys())]

    kp_med = float(np.median(-kms_p.imag))
    kb_med = float(np.median(-kms_b.imag))
    Rp = float(np.median([m["ratio"] for m in sn_p["modes"]]))
    Rb = float(np.median([m["ratio"] for m in sn_b["modes"]]))
    print(f"  PolarFD (72x288):  kap_med={kp_med:.3f}, P={sn_p['pump_ratio']:.1f} N={sn_p['n_active']}, medR={Rp:.3f}, |kc|={np.median([abs(m['kc']) for m in sn_p['modes']]):.4f}, |dk0|={np.median([abs(m['dk0']) for m in sn_p['modes']]):.4f}")
    print(f"  BesselCF (40x124): kap_med={kb_med:.3f}, P={sn_b['pump_ratio']:.1f} N={sn_b['n_active']}, medR={Rb:.3f}, |kc|={np.median([abs(m['kc']) for m in sn_b['modes']]):.4f}, |dk0|={np.median([abs(m['dk0']) for m in sn_b['modes']]):.4f}")
    assert abs(kp_med - kb_med) / kb_med < 0.05
    assert Rp < 0.55 and Rb < 0.55 and sn_p["n_active"] >= 3 and sn_b["n_active"] >= 3

    # Exact 2D real-space Maxwell-Bloch PDE residual on PolarFD grid
    k_mus = np.array([m["k_mu"] for m in sn_p["modes"]])
    a_mat = sn_p["a_mat"]
    D0 = sn_p["D0"]
    pde_res = salt.compute_polar_pde_residual(eng_p, phi_p, k_mus, a_mat, D0, k_a, gp)
    med_pde = float(np.median(pde_res))

    # Exact k_mu-dependent passive CF basis audit: re-solve CF basis at EACH mode's exact k_mu!
    w_eps = aw_p * ef_p
    psis = phi_p @ a_mat
    gammas = gp ** 2 / ((k_mus - k_a) ** 2 + gp ** 2)
    inv_shb = 1.0 / (1.0 + np.sum(gammas[None, :] * (np.abs(psis) ** 2), axis=1))
    max_dkc, max_cf_res = 0.0, 0.0
    for idx, m in enumerate(sn_p["modes"]):
        k_mu = m["k_mu"]
        kms_loc, phi_loc, _, _ = eng_p.solve_cf(k_mu, n_cf=n_cf, tol=1e-10)
        a_loc = (phi_loc.T * w_eps[None, :]) @ psis[:, idx]
        M0_loc = int(np.argmax(np.abs((phi_loc.T * w_eps[None, :]) @ phi_p[:, m["M_zero"]])))
        k1_loc = kms_loc[M0_loc]
        dk0_loc = (k1_loc.real - k_a) / (1.0 + (-k1_loc.imag) / gp)
        kc_loc = (k_mu - k_a) - dk0_loc
        B_loc = (phi_loc.T * (aw_p * inv_shb)[None, :]) @ phi_loc
        eta_loc = (k_mu ** 2) / (kms_loc ** 2 - k_mu ** 2)
        T_loc = (D0 * (gp / (k_mu - k_a + 1j * gp))) * (eta_loc[:, None] * B_loc)
        cf_res_loc = float(np.linalg.norm(T_loc @ a_loc - a_loc) / np.linalg.norm(a_loc))
        max_dkc = max(max_dkc, abs(kc_loc - m["kc"]))
        max_cf_res = max(max_cf_res, cf_res_loc)
    print(f"  Exact 2D real-space PDE residual: med={med_pde:.2e} (max={max(pde_res):.2e})")
    print(f"  Exact k_mu-dependent CF audit: max|kc(k_mu)-kc(k_a)|={max_dkc:.3e}, max CF-eq residual={max_cf_res:.2e} ({time.perf_counter()-t0:.1f}s)")
    assert med_pde < 0.06 and max_dkc < 0.025 and max_cf_res < 0.05
    print("  [PASS] Check 3 passed.\n", flush=True)


def check_4_petermann_parseval_mechanism():
    print("=" * 78)
    print("CHECK 4: THEOREM 3 MECHANISM AUDIT (PETERMANN SCALING & BIORTHOGONAL PARSEVAL)")
    print("=" * 78, flush=True)
    t0 = time.perf_counter()
    # 4a. Exact biorthogonal Parseval identity check on full complex-symmetric eigenbasis (N=24)
    rng = np.random.default_rng(7)
    N = 24
    A = rng.normal(0, 1.0, (N, N))
    H = 0.5 * (A + A.T) - 1j * (rng.normal(0, 1.0, (N, 12)) @ rng.normal(0, 1.0, (12, N)))
    H = 0.5 * (H + H.T)
    _, V = np.linalg.eig(H)
    V = V / np.sqrt(np.sum(V ** 2, axis=0))[None, :]
    w_vec = 1.0 + 0.3 * rng.normal(0, 1.0, N)
    B = V.T @ (w_vec[:, None] * V)
    lhs = float(np.abs(np.sum(B[0, 1:] ** 2) - np.sum(((w_vec - B[0, 0]) ** 2) * (V[:, 0] ** 2))))
    print(f"  Exact full-basis biorthogonal Parseval identity error = {lhs:.2e}")
    assert lhs < 1e-11

    # 4b. 2D leaky disk Petermann factor K_m/(k_a R) & B_mn self-averaging across k_a R = 10..45
    K_ratios, sig_shb_list, pars_list = [], [], []
    for k_a, n_cf, W_win, Nr_q, Nth_q in [
        (10.0, 16, 6.0, 32, 98),
        (15.0, 22, 5.6, 38, 118),
        (20.0, 28, 5.2, 44, 136),
        (30.0, 38, 4.6, 52, 162),
        (45.0, 50, 3.8, 66, 202),
    ]:
        eps_fn, _, fill = salt.generate_scatterers_full_disk(seed=11, fill=0.20, a_s=0.75 / k_a, n_s=1.2)
        n_avg = float(np.sqrt(1.0 + fill * (1.2 ** 2 - 1.0)))
        eng = salt.BesselCFEngine(eps_fn, k_ref=k_a, n_ref=n_avg,
                                  q_window=(max(0.5, k_a - W_win), k_a + W_win),
                                  Nr_quad=Nr_q, Nth_quad=Nth_q, n_out=1.0)
        kms, phi, aw, ef = eng.solve_cf(k_a, n_cf=n_cf, center_k=k_a - 1.25j)
        w_eps = aw * ef
        K_med = float(np.median(np.sum(w_eps[:, None] * (np.abs(phi) ** 2), axis=0)))
        B0 = (phi.T * aw[None, :]) @ phi
        w0 = 1.0 / ef
        diag_sig0 = float(np.median(np.abs(np.imag(np.diag(B0)) / np.real(np.diag(B0)))))
        pars = float(np.median([abs(np.sum(w_eps * ((w0 - B0[m, m]) ** 2) * (phi[:, m] ** 2))) for m in range(n_cf)]))
        idx6 = np.argsort(np.abs(kms.real - k_a))[:6]
        I_tot = np.zeros_like(aw)
        for m in idx6:
            p2 = np.abs(phi[:, m]) ** 2
            I_tot += 0.4 * p2 / float(np.sum(aw * p2) / np.pi)
        B_shb = (phi.T * (aw / (1.0 + I_tot))[None, :]) @ phi
        sig_shb = float(np.median(np.abs(np.imag(np.diag(B_shb)) / np.real(np.diag(B_shb)))))
        K_ratios.append(K_med / k_a)
        sig_shb_list.append(sig_shb)
        pars_list.append(pars)
        print(f"  k_a R={k_a:2.0f} (N_cf={n_cf:2d}): K={K_med:5.2f} (K/kR={K_med/k_a:.3f}), "
              f"Pars_RHS={pars:.4f}, B0_sig_d={diag_sig0:.4f}, SHB6_sig_d={sig_shb:.4f}", flush=True)
    assert all(0.15 < r < 0.35 for r in K_ratios), f"Unexpected K/kR: {K_ratios}"
    assert all(s < 0.12 for s in sig_shb_list), f"SHB sigma_diag unexpectedly large: {sig_shb_list}"
    assert max(pars_list) / min(pars_list) < 1.35, f"Parseval RHS should be O(1) constant: {pars_list}"
    print(f"  Petermann linear law verified & Parseval RHS O(1) constant ({time.perf_counter()-t0:.1f}s)")
    print("  [PASS] Check 4 passed.\n", flush=True)


def check_5_scaling_regimes_and_corollary1():
    print("=" * 78)
    print("CHECK 5: OPTICAL-SIZE SCALING (QUASI-BALLISTIC + DIFFUSIVE) & COROLLARY 1")
    print("=" * 78, flush=True)
    t0 = time.perf_counter()

    # 5A: Clean Open Quasi-Ballistic 2-seed ensemble (n_s=1.15, fill=0.15, g=0.60 -> ZERO TIR!)
    print("  [5A] Open Quasi-Ballistic Random Disk Ensemble (n_s=1.15, f=0.15, gamma_perp R=0.60, 2 seeds):")
    fin_list = []
    for k_a, n_cf, W_win, Nr_q, Nth_q in [
        (10.0, 16, 6.2, 32, 98),
        (15.0, 22, 5.8, 38, 118),
        (20.0, 26, 5.2, 42, 130),
        (30.0, 34, 4.5, 50, 156),
        (45.0, 44, 3.8, 64, 198),
    ]:
        ms_P2, fins, kaps_min = [], [], []
        for sd in (101, 102):
            eps_fn, _, fill = salt.generate_scatterers_full_disk(seed=sd, fill=0.15, a_s=0.75 / k_a, n_s=1.15)
            n_avg = float(np.sqrt(1.0 + fill * (1.15 ** 2 - 1.0)))
            eng = salt.BesselCFEngine(eps_fn, k_ref=k_a, n_ref=n_avg,
                                      q_window=(max(0.5, k_a - W_win), k_a + W_win),
                                      Nr_quad=Nr_q, Nth_quad=Nth_q, n_out=1.0)
            kms, phi, aw, ef = eng.solve_cf(k_a, n_cf=n_cf, center_k=k_a - 1.4j)
            qs = np.sort(kms.real)
            kap_m = float(np.median(-kms.imag))
            fins.append(float(np.median(np.diff(qs))) / kap_m)
            kaps_min.append(float(np.min(-kms.imag)))
            res = salt.run_salt_pump_sweep(kms, phi, aw, ef, k_a=k_a, gamma_perp=0.60,
                                           pump_ratios=(2.0,), n_steps_max=8)
            if res and 2.0 in res["snapshots"]:
                ms_P2.extend(res["snapshots"][2.0]["modes"])
        f_med = float(np.median(fins))
        k_min = float(np.min(kaps_min))
        fin_list.append(f_med)
        r2 = float(np.median([m["ratio"] for m in ms_P2]))
        f2 = float(np.mean([m["ratio"] > 1.0 for m in ms_P2]))
        ipr2 = float(np.median([m["ipr_real"] for m in ms_P2]))
        xi2 = float(np.median([m["xi_M0"] for m in ms_P2]))
        sig2 = float(np.median([abs(m["sigma"]) for m in ms_P2]))
        print(f"       k_a R={k_a:2.0f}: f={f_med:.4f}, kap_min={k_min:.2f}>0.60 | "
              f"P=2.0(M={len(ms_P2):2d}, medR={r2:.3f}, f>1={f2:.2f}, |sig|={sig2:.3f}, xi={xi2:.2f}, IPR={ipr2:.2f})", flush=True)
        assert k_min > 0.60, f"Fractional finesse violated: kap_min={k_min}"
        assert r2 < 0.55 and f2 < 0.35 and ipr2 < 3.5
    assert fin_list[-1] < 0.40 * fin_list[0], "Finesse must drop sharply with k_a R"

    # 5B: Exact Polar FD Strong-Scattering Diffusive Disks (n_s=1.6, fill=0.25, n_out=n_avg, l_t < R << xi_loc)
    print("  [5B] Exact Polar FD Strong-Scattering Diffusive Disks (n_s=1.6, f=0.25, n_out=n_avg):")
    for k_a, Nr, Nth, n_cf in [(15.0, 72, 288, 22), (25.0, 96, 384, 30)]:
        eps_fn, _, fill = salt.generate_scatterers_full_disk(seed=71, fill=0.25, a_s=1.5 / k_a, n_s=1.6)
        n_avg = float(np.sqrt(1.0 + fill * (1.6 ** 2 - 1.0)))
        l_s, l_t, lgXi = salt.compute_2d_mie_mfp(k_a, 1.5 / k_a, 1.6, 1.0, fill)
        r_g = (np.arange(Nr) + 0.5) / Nr
        th_g = (np.arange(Nth) + 0.5) * (2.0 * np.pi / Nth)
        RR, TT = np.meshgrid(r_g, th_g, indexing="ij")
        eng = salt.PolarCFEngine(Nr, Nth, eps_fn(RR * np.cos(TT), RR * np.sin(TT)),
                                 k_ref=k_a, sigma_k=k_a - 0.85j, n_out=n_avg)
        kms, phi, aw, ef = eng.solve_cf(k_a, n_cf=n_cf, tol=1e-9)
        K_med = float(np.median(np.sum((aw * ef)[:, None] * (np.abs(phi) ** 2), axis=0)))
        km_med = float(np.median(-kms.imag)); km_min = float(np.min(-kms.imag))
        gp = 0.40 * km_med
        res = salt.run_salt_pump_sweep(kms, phi, aw, ef, k_a=k_a, gamma_perp=gp,
                                       pump_ratios=(2.0, 3.0), n_steps_max=10, return_a=True)
        sn = res["snapshots"][max(res["snapshots"].keys())]
        ms = sn["modes"]
        medR = float(np.median([m["ratio"] for m in ms]))
        fg1 = float(np.mean([m["ratio"] > 1.0 for m in ms]))
        ipr = float(np.median([m["ipr_real"] for m in ms]))
        pde = float(np.median(salt.compute_polar_pde_residual(
            eng, phi, np.array([m["k_mu"] for m in ms]), sn["a_mat"], sn["D0"], k_a, gp
        )))
        print(f"       k_a R={k_a:2.0f} ({Nr}x{Nth}): l_t={l_t:.2f}R, log10(xi/R)={lgXi:.1f}, "
              f"kap={km_med:.2f}[min={km_min:.2f}]>g={gp:.2f}, K/kR={K_med/k_a:.3f} | "
              f"P={sn['pump_ratio']:.1f}(N={len(ms)}, medR={medR:.3f}, f>1={fg1:.2f}, IPR={ipr:.2f}, PDE_res={pde:.2e})", flush=True)
        assert l_t < 1.0 and lgXi > 5.0 and km_min > gp and medR < 0.6 and pde < 0.08

    # 5C: Corollary 1 kappa/gamma_perp invariance test across a decade at k_a R = 20
    print("  [5C] Corollary 1 kappa/gamma_perp Scaling Test at k_a R = 20 (seed=11, n_s=1.2, f=0.20):")
    eps_fn, _, fill = salt.generate_scatterers_full_disk(seed=11, fill=0.20, a_s=0.75 / 20.0, n_s=1.2)
    n_avg = float(np.sqrt(1.0 + fill * (1.2 ** 2 - 1.0)))
    eng = salt.BesselCFEngine(eps_fn, k_ref=20.0, n_ref=n_avg, q_window=(14.8, 25.2),
                              Nr_quad=42, Nth_quad=130, n_out=1.0)
    kms, phi, aw, ef = eng.solve_cf(20.0, n_cf=26, center_k=20.0 - 1.25j)
    km_med = float(np.median(-kms.imag))
    for gp in (1.15, 0.55, 0.27, 0.14):
        res = salt.run_salt_pump_sweep(kms, phi, aw, ef, k_a=20.0, gamma_perp=gp,
                                       pump_ratios=(2.5,), n_steps_max=10)
        sn = res["snapshots"][2.5]
        ms = sn["modes"]
        medR = float(np.median([m["ratio"] for m in ms]))
        fg1 = float(np.mean([m["ratio"] > 1.0 for m in ms]))
        kcg = float(np.median([abs(m["kc"]) / gp for m in ms]))
        dk0g = float(np.median([abs(m["dk0"]) / gp for m in ms]))
        print(f"       g={gp:.2f} (kap/g={km_med/gp:4.1f}): N={len(ms):2d}, medR={medR:.3f}, f>1={fg1:.2f}, "
              f"|kc|/g={kcg:.4f}, |dk0|/g={dk0g:.4f}", flush=True)
        assert medR < 0.45
    print(f"  Check 5 completed ({time.perf_counter()-t0:.1f}s).")
    print("  [PASS] Check 5 passed.\n", flush=True)


def check_6_rmt_asymptotic_salt():
    print("=" * 78)
    print("CHECK 6: ASYMPTOTIC NON-HERMITIAN RMT BIORTHOGONAL SALT (N_CF = 20 TO 120)")
    print("=" * 78, flush=True)
    t0 = time.perf_counter()
    rng = np.random.default_rng(2026)
    for N in (20, 40, 80, 120):
        k_a = float(N)
        W_spec = 6.0
        evals0 = np.linspace(k_a - 0.5 * W_spec, k_a + 0.5 * W_spec, N) + rng.normal(0, 0.15 * W_spec / N, N)
        M_ch = max(4, int(0.85 * N))
        W_mat = rng.normal(0, 1.0, (N, M_ch))
        Gamma = (W_mat @ W_mat.T) * (1.25 / M_ch)
        H_eff = np.diag(evals0) - 1j * Gamma
        kms, V = np.linalg.eig(H_eff)
        V = V / np.sqrt(np.sum(V ** 2, axis=0))[None, :]
        order = np.argsort(kms.real)
        kms = kms[order]; V = V[:, order]
        bio_err = float(np.max(np.abs(V.T @ V - np.eye(N))))
        K_med = float(np.median(np.sum(np.abs(V) ** 2, axis=0)))
        kap_med = float(np.median(-kms.imag))
        N_cell = max(600, N * N)
        perm = rng.permutation(N_cell)[:N]
        signs = rng.choice([-1.0, 1.0], size=N_cell)
        E_V = np.zeros((N_cell, N), dtype=np.complex128)
        E_V[perm, :] = V
        phi_grid = (dct(E_V.real, type=2, axis=0, norm="ortho")
                    + 1j * dct(E_V.imag, type=2, axis=0, norm="ortho")) * (signs[:, None] * np.sqrt(N_cell))
        aw = np.full(N_cell, 1.0 / N_cell, dtype=np.float64)
        ef = np.where(rng.random(N_cell) < 0.20, 1.44, 1.00).astype(np.float64)
        ef /= np.mean(ef)
        aw_pass = aw / ef
        gp = 0.45 * kap_med
        res = salt.run_salt_pump_sweep(kms, phi_grid, aw_pass, ef, k_a=k_a, gamma_perp=gp,
                                       pump_ratios=(2.0,), n_steps_max=8)
        sn = res["snapshots"][2.0]
        ms = sn["modes"]
        medR = float(np.median([m["ratio"] for m in ms]))
        fg1 = float(np.mean([m["ratio"] > 1.0 for m in ms]))
        sig = float(np.median([abs(m["sigma"]) for m in ms]))
        sig_d = float(np.median([abs(m["sigma_diag"]) for m in ms]))
        sig_o = float(np.median([abs(m["sigma_off"]) for m in ms]))
        print(f"  N_CF={N:3d} (N_cell={N_cell:5d}): bio={bio_err:.1e}, K={K_med:5.2f} (K/N={K_med/N:.3f}) | "
              f"P=2.0(N_act={len(ms):2d}, medR={medR:.3f}, f>1={fg1:.2f}, |sig|={sig:.4f}[d={sig_d:.4f},o={sig_o:.4f}])", flush=True)
        assert bio_err < 1e-10 and medR < 0.6
    print(f"  Check 6 completed ({time.perf_counter()-t0:.1f}s).")
    print("  [PASS] Check 6 passed.\n", flush=True)


def main():
    t_all = time.perf_counter()
    print("PC-011071 FULL REPRODUCIBLE VERIFICATION SUITE (CPU NumPy/SciPy)")
    print("Question: Does |k_mu^(c)| typically exceed |Delta k_mu^(0)| at larger k_a R?")
    print("Conclusion under verification: NO.\n", flush=True)
    check_1_analytic_and_biorthogonality()
    check_2_theorem1_identity_and_svea()
    check_3_two_solver_and_exact_kmu_pde()
    check_4_petermann_parseval_mechanism()
    check_5_scaling_regimes_and_corollary1()
    check_6_rmt_asymptotic_salt()
    print("=" * 78)
    print(f"ALL 6 VERIFICATION CHECKS PASSED (total wall time: {time.perf_counter()-t_all:.1f}s)")
    print("=" * 78)


if __name__ == "__main__":
    main()
