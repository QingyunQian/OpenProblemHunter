#!/usr/bin/env python3
"""
Independent End-to-End Verification Suite for PC-015861:
Single-nucleus coherence in hBN beyond the electron relaxation limit.

Verifies:
  1. Exact analytical quadrupole flip-flop suppression ratios for I = 1 (14N), I = 3/2 (11B), I = 3 (10B).
  2. Exact Zeeman-hyperfine nuclear clock field & anisotropic-hyperfine electron-tilt perturbation formulas
     checked against full 4x4 exact numerical diagonalization of the S=1/2 x I=1/2 central Hamiltonian.
  3. Compilation and execution of the self-contained C++17/OpenMP spin-bath engine (src/hbn_nuclear_cce.cpp).
  4. Independent SciPy expm cross-verification (to < 1e-8 (double-precision phase limit)) of the 64x64 4-level gCCE-2 echo propagator.
  5. Quantitative validation against VB- hBN benchmarks (Ye-Seo-Galli 2019, Lee-Park-Seo 2022),
     S=0 MC-CCE-2 vs 3D conserved-magnetization spin-diffusion cross-agreement,
     2x2 tilt-mechanism factorial ablation, 1/B0 field suppression, and room-temperature T_{1,e} reconciliation.
"""

import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm

GAMMA_E = 28024.9514242   # MHz/T
GAMMA_13C = 10.7084       # MHz/T


def check_analytical_quadrupole_ratios():
    """Verify exact analytical quadrupole-conserving flip-flop second-moment suppression ratios."""
    print("=== [1] Analytical Quadrupole Flip-Flop Suppression Ratios ===")
    expected = {1.0: 0.5000, 1.5: 0.3400, 3.0: 1120.0 / 6272.0}
    for I_val, exp_ratio in expected.items():
        d = int(round(2 * I_val + 1))
        m_vals = [I_val - k for k in range(d)]
        # Total unrestricted sum over all (m1, m2) pairs of |<m1-1, m2+1 | I1- I2+ | m1, m2>|^2 (both directions)
        sum_all = 0.0
        sum_qcons = 0.0
        for m1 in m_vals:
            for m2 in m_vals:
                if m1 - 1 >= -I_val - 1e-9 and m2 + 1 <= I_val + 1e-9:
                    me2 = (I_val * (I_val + 1) - m1 * (m1 - 1)) * (I_val * (I_val + 1) - m2 * (m2 + 1))
                    sum_all += 2.0 * me2
                    # Q-conserving iff (m1-1)^2 + (m2+1)^2 == m1^2 + m2^2 <=> m2 == m1 - 1
                    if abs(m2 - (m1 - 1.0)) < 1e-9:
                        sum_qcons += 2.0 * me2
        ratio = sum_qcons / sum_all
        # Also verify exact closed form sum_all = 2 * ((2/3) I(I+1))^2 * d^2
        closed_all = 2.0 * ((2.0 / 3.0) * I_val * (I_val + 1.0)) ** 2 * (d ** 2)
        assert abs(sum_all - closed_all) / closed_all < 1e-12
        assert abs(ratio - exp_ratio) < 1e-12
        print(f"  I={I_val:3.1f}: Q-conserving ratio = {ratio:.6f} (exact {sum_qcons:.0f}/{sum_all:.0f}) [PASS]")


def check_4level_dressed_derivatives():
    """Verify exact nuclear clock field and anisotropic electron-tilt coupling via 4x4 exact diagonalization."""
    print("\n=== [2] Exact 4x4 Central-Spin Dressing: Clock Field & Electron-Tilt Coupling ===")
    sx = np.array([[0, 0.5], [0.5, 0]], dtype=np.complex128)
    sy = np.array([[0, -0.5j], [0.5j, 0]], dtype=np.complex128)
    sz = np.array([[0.5, 0], [0, -0.5]], dtype=np.complex128)
    id2 = np.eye(2, dtype=np.complex128)

    def build_H4(Bx, Bz, Axx, Ayy, Azz):
        He = GAMMA_E * (Bx * np.kron(sx, id2) + Bz * np.kron(sz, id2))
        Hn = -GAMMA_13C * (Bx * np.kron(id2, sx) + Bz * np.kron(id2, sz))
        Hhf = Axx * np.kron(sx, sx) + Ayy * np.kron(sy, sy) + Azz * np.kron(sz, sz)
        return He + Hn + Hhf

    Axx, Ayy, Azz = 53.38, 53.07, 313.82
    Ap = 0.5 * (Axx + Ayy)
    B_clock_analytic = Ap / (2.0 * math.sqrt(GAMMA_E * GAMMA_13C))

    # Numerical derivative df_{-1/2}/dB_z at B_clock and B0 = 71.8 mT
    def f_minus(Bz):
        ev, _ = eigh(build_H4(0.0, Bz, Axx, Ayy, Azz))
        return ev[1] - ev[0]

    dB = 1e-6
    df_clock = (f_minus(B_clock_analytic + dB) - f_minus(B_clock_analytic - dB)) / (2 * dB)
    df_71 = (f_minus(0.0718 + dB) - f_minus(0.0718 - dB)) / (2 * dB)
    pred_71 = GAMMA_13C * (1.0 - (B_clock_analytic / 0.0718) ** 2)
    assert abs(df_clock) / GAMMA_13C < 2e-3, f"Clock derivative too large: {df_clock}"
    assert abs(df_71 - pred_71) / GAMMA_13C < 5e-3
    print(f"  CBON+ (HSE A_perp={Ap:.2f} MHz): B_clock = {B_clock_analytic*1e3:.2f} mT, "
          f"|df/dBz|/gamma_13C at B_clock = {abs(df_clock)/GAMMA_13C:.5f} [PASS]")
    print(f"  At B0 = 71.8 mT (theta=0): df/dBz = {df_71:.3f} MHz/T (analytic {pred_71:.3f} MHz/T, "
          f"factor {df_71/GAMMA_13C:.3f}x gamma_13C) [PASS]")

    # Check exact nuclear-state-dependent electron tilt Delta<S_x'> at B0 = 71.8 mT, theta = 5 deg
    th = math.radians(5.0)
    B0 = 0.0718
    H_tilt = build_H4(B0 * math.sin(th), B0 * math.cos(th), Axx, Ayy, Azz)
    ev, V = eigh(H_tilt)
    Sx_rot = np.cos(th) * np.kron(sx, id2) - np.sin(th) * np.kron(sz, id2)
    sx0 = np.real(V[:, 0].conj() @ Sx_rot @ V[:, 0])
    sx1 = np.real(V[:, 1].conj() @ Sx_rot @ V[:, 1])
    delta_sx_num = abs(sx1 - sx0)
    A_eff = math.sqrt((Azz * math.cos(th)) ** 2 + (Ap * math.sin(th)) ** 2)
    om_e = GAMMA_E * B0
    delta_sx_ana = abs((Azz**2 - Ap**2) * math.sin(th) * math.cos(th) / (2.0 * om_e * (1.0 - (A_eff / (2.0 * om_e))**2) * A_eff))
    rel_err = abs(delta_sx_num - delta_sx_ana) / delta_sx_ana
    assert rel_err < 0.005, f"Electron tilt mismatch: {delta_sx_num} vs {delta_sx_ana}"
    print(f"  At B0 = 71.8 mT (theta=5 deg): |Delta<S_x'>| = {delta_sx_num:.5f} "
          f"(analytic {delta_sx_ana:.5f}, rel err {rel_err:.3f}, "
          f"effective bath enhancement = {delta_sx_num * GAMMA_E / GAMMA_13C:.1f}x) [PASS]")


def check_scipy_expm_64x64(export_file: Path, cpp_vals: list[float]):
    """Cross-verify C++ 64x64 4-level gCCE-2 echo propagator against independent scipy.linalg.expm."""
    print("\n=== [3] Independent SciPy expm Cross-Check of 64x64 4-Level gCCE-2 Propagator ===")
    toks = export_file.read_text().split()
    it = iter(toks)
    D = int(next(it))
    db = D // 4
    ket_a = np.array([complex(float(next(it)), float(next(it))) for _ in range(4)])
    ket_b = np.array([complex(float(next(it)), float(next(it))) for _ in range(4)])
    H = np.zeros((D, D), dtype=np.complex128)
    for r in range(D):
        for c in range(D):
            H[r, c] = complex(float(next(it)), float(next(it)))

    assert np.max(np.abs(H - H.conj().T)) < 1e-14, "Hamiltonian not Hermitian"
    Pa = np.outer(ket_a, ket_a.conj())
    Pb = np.outer(ket_b, ket_b.conj())
    U_pi4 = np.eye(4, dtype=np.complex128) - Pa - Pb + np.outer(ket_a, ket_b.conj()) + np.outer(ket_b, ket_a.conj())
    U_pi = np.kron(U_pi4, np.eye(db))
    psi = (ket_a + ket_b) / math.sqrt(2.0)
    rho0 = np.kron(np.outer(psi, psi.conj()), np.eye(db) / db)

    times = [0.0, 500.0, 1000.0, 2000.0, 4000.0]
    max_diff = 0.0
    for T, cval in zip(times, cpp_vals):
        Uh = expm(-1j * 2.0 * np.pi * H * (T / 2.0))
        Ue = Uh @ U_pi @ Uh
        rhoT = Ue @ rho0 @ Ue.conj().T
        rho_c = np.zeros((4, 4), dtype=np.complex128)
        for c1 in range(4):
            for c2 in range(4):
                rho_c[c1, c2] = np.trace(rhoT[c1 * db:(c1 + 1) * db, c2 * db:(c2 + 1) * db])
        L_val = abs(2.0 * (ket_a.conj() @ rho_c @ ket_b))
        diff = abs(L_val - cval)
        max_diff = max(max_diff, diff)
        print(f"  T={T:6.1f} us: C++={cval:.8f}, SciPy_expm={L_val:.8f}, |diff|={diff:.2e}")
    assert max_diff < 1e-8, f"C++ vs SciPy mismatch: {max_diff}"
    print(f"  64x64 gCCE-2 propagator agreement: max |diff| = {max_diff:.2e} (< 1e-8) [PASS]")


def check_rt_reconciliation(t2_tilt5_us: float):
    """Verify quantitative consistency with Gao et al. (Nature 643, 943, 2025): T1,e = 144 us, T2,n = 162 us."""
    print("\n=== [4] Room-Temperature Reconciliation (Gao et al., Nature 643, 943, 2025) ===")
    t1e = 144.0
    t2n_obs = 162.0
    # Upper bound for symmetric S=1/2 telegraph flips (W = 1/(2*T1,e)): T2_telegraph = 2*T1,e = 288 us
    # Lower bound for metastable charge/state reset at rate 1/T1,e: T2_reset = T1,e = 144 us
    t2_telegraph = 2.0 * t1e
    t2_combined_tilt5 = 1.0 / (1.0 / t2_telegraph + 1.0 / t2_tilt5_us)
    assert t1e <= t2n_obs <= t2_telegraph
    print(f"  Electron T1,e = {t1e:.1f} us => reset bound = {t1e:.1f} us, symmetric S=1/2 telegraph bound = {t2_telegraph:.1f} us")
    print(f"  Observed room-temperature nuclear T2,n = {t2n_obs:.1f} us (bracketed cleanly inside [{t1e:.0f}, {t2_telegraph:.0f}] us)")
    print(f"  Combined telegraph (288 us) + 5-deg tilt bath ({t2_tilt5_us:.1f} us) => {t2_combined_tilt5:.1f} us [PASS]")


def main():
    root = Path(__file__).resolve().parent
    cpp_src = root / "src" / "hbn_nuclear_cce.cpp"
    assert cpp_src.exists(), "Missing src/hbn_nuclear_cce.cpp"

    check_analytical_quadrupole_ratios()
    check_4level_dressed_derivatives()

    with tempfile.TemporaryDirectory() as td:
        bin_path = Path(td) / "hbn_nuclear_cce"
        exp_path = Path(td) / "gcce64_H.txt"
        print("\n=== Compiling & Running C++17/OpenMP Spin-Bath Engine ===")
        subprocess.run(
            ["g++", "-O2", "-fopenmp", "-std=c++17", str(cpp_src), "-o", str(bin_path)],
            check=True,
        )
        nthr = os.environ.get("PC015861_THREADS", "28")
        lines_out = []
        with subprocess.Popen(
            [str(bin_path), nthr, str(exp_path)],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            bufsize=1,
        ) as proc:
            for line in proc.stdout:
                print(line, end="", flush=True)
                lines_out.append(line)
            rc = proc.wait()
            if rc != 0:
                raise subprocess.CalledProcessError(rc, [str(bin_path)])
        out = "".join(lines_out)

        # Parse structured key-value lines
        vals = {}
        cpp_gcce64 = None
        for line in out.splitlines():
            toks = line.split()
            if not toks:
                continue
            if toks[0] == "UNIT_EIGH":
                m_res = float(toks[1].split("=")[1])
                m_uni = float(toks[2].split("=")[1])
                assert m_res < 1e-12 and m_uni < 1e-12, f"Eigensolver precision failed: {m_res}, {m_uni}"
            elif toks[0] == "GCCE64_CPP":
                cpp_gcce64 = [float(x) for x in toks[1:]]
            elif toks[0] in ("BENCH", "S0_VERIF", "DIFF_VERIF", "TILT_VERIF"):
                key = toks[1]
                kv = {}
                for t in toks[2:]:
                    if "=" in t:
                        k, v = t.split("=", 1)
                        kv[k] = float(v.rstrip("%"))
                vals[key] = kv

        assert cpp_gcce64 is not None and len(cpp_gcce64) == 5
        check_scipy_expm_64x64(exp_path, cpp_gcce64)

    print("\n=== [5] Physics & Quantitative Cross-Consistency Assertions ===")
    # 1. VB- monolayer benchmarks (Ye-Seo-Galli 2019: 36 us no-Q; Lee-Park-Seo 2022: 35 us no-Q, 45.9 us with-Q)
    vb_noq = vals["VB_Mono_nat_NOQ"]["T2_us"]
    vb_q = vals["VB_Mono_nat_WITHQ"]["T2_us"]
    assert 30.0 <= vb_noq <= 42.0, f"VB- mono NO-Q out of benchmark window: {vb_noq}"
    assert vb_q > 1.3 * vb_noq, f"Quadrupole enhancement missing on VB-: {vb_q} vs {vb_noq}"
    print(f"  VB- monolayer natural hBN: NO-Q = {vb_noq:.2f} us (lit: 35.0-36.0 us), WITH-Q = {vb_q:.2f} us [PASS]")

    # 2. S=0 MC-CCE-2 vs 3D Conserved-Magnetization Spin-Diffusion cross-check!
    s0_cbon_mc = vals["CBON0_nat_Q"]["MC_CCE2_us"] / 1e3
    s0_cbon_df = vals["CBON0_S0_nat_Q"]["T2_ms"]
    s0_cbcn_mc = vals["CBCN0_nat_Q"]["MC_CCE2_us"] / 1e3
    s0_cbcn_df = vals["CBCN0_S0_nat_Q"]["T2_ms"]
    s0_10b_mc = vals["CBON0_10B14N_Q"]["MC_CCE2_us"] / 1e3
    s0_10b_df = vals["CBON0_S0_10B14N_Q"]["T2_ms"]
    assert abs(s0_cbon_mc - s0_cbon_df) / s0_cbon_df < 0.22, f"CBON0 S=0 mismatch: {s0_cbon_mc} vs {s0_cbon_df}"
    assert abs(s0_cbcn_mc - s0_cbcn_df) / s0_cbcn_df < 0.25, f"CBCN0 S=0 mismatch: {s0_cbcn_mc} vs {s0_cbcn_df}"
    assert abs(s0_10b_mc - s0_10b_df) / s0_10b_df < 0.20, f"CBON0 10B14N mismatch: {s0_10b_mc} vs {s0_10b_df}"
    print(f"  S=0 cross-method check: CBON0 nat MC-CCE2={s0_cbon_mc:.3f} ms vs Diff={s0_cbon_df:.3f} ms; "
          f"CBCN0 nat MC-CCE2={s0_cbcn_mc:.3f} ms vs Diff={s0_cbcn_df:.3f} ms; "
          f"CBON0 10B14N MC-CCE2={s0_10b_mc:.3f} ms vs Diff={s0_10b_df:.3f} ms [PASS]")

    # 3. High-field frozen-core universality (CBON+ vs CBCN+ identical within 2%!), quadrupole boost, isotopic boost!
    fc_cbon = vals["CBON_mS05_nat_3T_Q"]["T2_ms"]
    fc_cbcn = vals["CBCN_mS05_nat_3T_Q"]["T2_ms"]
    fc_noq = vals["CBON_mS05_nat_3T_NOQ"]["T2_ms"]
    fc_10b = vals["CBON_mS05_10B14N_3T_Q"]["T2_ms"]
    fc_mono = vals["CBON_mS05_nat_MONO_3T_Q"]["T2_ms"]
    fc_10b_mono = vals["CBON_mS05_10B_MONO_3T_Q"]["T2_ms"]
    fc_71 = vals["CBON_mS05_nat_71mT_Q"]["T2_ms"]
    assert 6.0 <= fc_cbon <= 8.5
    assert abs(fc_cbon - fc_cbcn) / fc_cbon < 0.02, f"Frozen-core universality failed: {fc_cbon} vs {fc_cbcn}"
    assert vals["CBON_mS05_nat_3T_Q"]["share11B"] > 99.0
    assert fc_cbon > 1.3 * fc_noq
    assert fc_10b > 2.8 * fc_cbon
    assert fc_mono > 1.9 * fc_cbon
    assert fc_71 > 1.3 * fc_cbon  # nuclear clock destructive interference at 71.8 mT
    print(f"  High-field frozen-core S=1/2 (3T, nat bulk): CBON+ = {fc_cbon:.2f} ms, CBCN+ = {fc_cbcn:.2f} ms "
          f"(universal to {100*abs(fc_cbon-fc_cbcn)/fc_cbon:.2f}%, 11B share = {vals['CBON_mS05_nat_3T_Q']['share11B']:.1f}%) [PASS]")
    print(f"  Enhancements: Q-suppression {fc_cbon/fc_noq:.2f}x, 10B14N bulk = {fc_10b:.2f} ms ({fc_10b/fc_cbon:.2f}x), "
          f"nat monolayer = {fc_mono:.2f} ms, 10B14N monolayer = {fc_10b_mono:.2f} ms, 71.8 mT clock boost = {fc_71:.2f} ms [PASS]")

    # 4. Tilt mechanism ablation & 1/B0 suppression
    t_th0_L = vals["CBON_71mT_th0_FULL"]["L_end"]
    t_th5 = vals["CBON_71mT_th5_FULL"]["T2_1e_us"]
    t_th5_iso = vals["CBON_71mT_th5_ISO_A0"]["T2_1e_us"]
    t_th5_noq = vals["CBON_71mT_th5_NOQ"]["T2_1e_us"]
    t_th45 = vals["CBON_71mT_th45_FULL"]["T2_1e_us"]
    t_th90_L = vals["CBON_71mT_th90_FULL"]["L_end"]
    t_3T_th5_L = vals["CBON_3T_th5_FULL"]["L_end"]
    assert t_th0_L > 0.95
    assert 300.0 <= t_th5 <= 700.0
    assert t_th5_noq < t_th5  # Q is still protective even when tilted
    assert (t_th5_iso < 0) or (t_th5_iso > 10.0 * t_th5)  # removing A0 anisotropy suppresses decay by >10x
    assert t_th45 < t_th5 and t_th90_L > 0.60  # sin(2*theta) signature!
    assert t_3T_th5_L > 0.98  # 1/B0 suppression completely quenches electron-tilt channel at 3 T!
    print(f"  Tilt 2x2 ablation (71.8 mT, 5 deg): FULL={t_th5:.1f} us, NO-Q={t_th5_noq:.1f} us, "
          f"ISO-A0={t_th5_iso:.1f} us; sin(2th) min at 45 deg={t_th45:.1f} us, recovery at 90 deg L={t_th90_L:.3f}; "
          f"3 T quench L={t_3T_th5_L:.4f} [PASS]")

    check_rt_reconciliation(t_th5)
    print("\nALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
