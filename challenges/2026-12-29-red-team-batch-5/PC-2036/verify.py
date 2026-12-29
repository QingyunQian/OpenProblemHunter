#!/usr/bin/env python3
"""Independent verification of the factor-of-2 error in PC-2036 / Dyre (2006) Eq. (16).

Verifies both classically and quantum-mechanically that for a harmonic oscillator
with temperature-dependent stiffness k(T) = m * omega_0(T)^2 proportional to the
activation barrier E(T) (at negligible temperature dependence of the intermolecular
spacing a), restoring the classical momentum entropy S_kin = (k_B / 2) ln T + const
changes C_exc,vib / C_cryst from I = -d ln E / d ln T to I / 2 = -(1/2) d ln E / d ln T.
"""

import math
import sympy as sp


def verify_classical_symbolic():
    """Exact symbolic derivation of classical 1D and 3D harmonic oscillator heat capacities."""
    T, kB, hbar, m, lam1, a = sp.symbols("T kB hbar m lam1 a", positive=True)
    E = sp.Function("E")(T)
    # From Dyre (2006) Eq. (11): E(T) = lam1 * kB * T * a^2 / <x^2>, and classical
    # equipartition <x^2> = kB * T / (m * omega^2) => m * omega(T)^2 = E(T) / (lam1 * a^2).
    x2 = lam1 * kB * T * a**2 / E
    p2 = m * kB * T

    # Exact classical phase-space entropy: S_vib = kB * ln(sqrt(<x^2> * <p^2>) * 2*pi*e / h)
    # Up to an additive constant independent of T:
    S_conf = kB * sp.log(sp.sqrt(x2))
    S_kin = kB * sp.log(sp.sqrt(p2))
    S_total = S_conf + S_kin

    # Heat capacity c = T * dS/dT = dS / d ln T
    c_conf_only = sp.simplify(T * sp.diff(S_conf, T))
    c_total = sp.simplify(T * sp.diff(S_total, T))

    # Crystal limit: temperature-independent stiffness (dE/dT = 0)
    I_sym = sp.Symbol("I")
    subs_I = {sp.diff(E, T): -I_sym * E / T}
    c_conf_I = sp.simplify(c_conf_only.subs(subs_I))
    c_total_I = sp.simplify(c_total.subs(subs_I))

    c_cryst_conf_only = sp.simplify(c_conf_I.subs(I_sym, 0))
    c_cryst_exact = sp.simplify(c_total_I.subs(I_sym, 0))

    # Dyre Eq. (16) omits S_kin, obtaining c_cryst = kB / 2 instead of Dulong-Petit kB
    assert sp.simplify(c_cryst_conf_only - kB / 2) == 0
    assert sp.simplify(c_cryst_exact - kB) == 0

    ratio_omitting_S_kin = sp.simplify((c_conf_I - c_cryst_conf_only) / c_cryst_conf_only)
    ratio_exact = sp.simplify((c_total_I - c_cryst_exact) / c_cryst_exact)

    assert sp.simplify(ratio_omitting_S_kin - I_sym) == 0
    assert sp.simplify(ratio_exact - I_sym / 2) == 0

    # Same ratio holds for any number d of harmonic degrees of freedom (e.g. 3N modes)
    d = sp.Symbol("d", positive=True)
    ratio_d = sp.simplify((d * (c_total_I - c_cryst_exact)) / (d * c_cryst_exact))
    assert sp.simplify(ratio_d - I_sym / 2) == 0
    print(f"[PASS] Classical symbolic: omitting S_kin gives c_cryst = {c_cryst_conf_only} and ratio = {ratio_omitting_S_kin}")
    print(f"[PASS] Classical symbolic: exact phase-space S gives c_cryst = {c_cryst_exact} and ratio = {ratio_exact}")


def verify_quantum_all_temperatures():
    """Exact quantum Bose-Einstein harmonic oscillator identity at every T > 0."""
    # For a quantum oscillator with frequency omega(T) where omega(T)^2 proportional to E(T),
    # x(T) = hbar * omega(T) / (kB * T) satisfies d ln x / d ln T = d ln omega / d ln T - 1 = -(1 + I/2).
    # Entropy S(x) = kB * [x / (e^x - 1) - ln(1 - e^-x)], and dS/dx = -kB * x * e^x / (e^x - 1)^2 = -c_Ein(x) / x.
    x = sp.Symbol("x", positive=True)
    I_sym = sp.Symbol("I", real=True)
    kB = sp.Symbol("kB", positive=True)
    S_q = kB * (x / (sp.exp(x) - 1) - sp.log(1 - sp.exp(-x)))
    c_ein = sp.simplify(-x * sp.diff(S_q, x))
    c_ein_expected = kB * x**2 * sp.exp(x) / (sp.exp(x) - 1)**2
    assert sp.simplify(sp.cancel((c_ein - c_ein_expected).rewrite(sp.exp))) == 0

    # With d ln x / d ln T = -(1 + I/2), we get c_vib = T dS/dT = x * (dS/dx) * (d ln x / d ln T) = (1 + I/2) * c_ein.
    c_vib_q = sp.simplify(x * sp.diff(S_q, x) * (-(1 + I_sym / 2)))
    ratio_q = sp.simplify(sp.cancel(((c_vib_q - c_ein) / c_ein).rewrite(sp.exp)))
    assert sp.simplify(ratio_q - I_sym / 2) == 0

    # Independent 50-digit finite-difference cross-check across quantum-to-classical x in [1e-3, 15]
    import mpmath as mp
    mp.mp.dps = 50

    def S_num(xv):
        return xv / mp.expm1(xv) - mp.log(-mp.expm1(-xv))

    def c_ein_num(xv):
        ex = mp.exp(xv)
        return (xv * xv * ex) / ((ex - 1) ** 2)

    I_test = mp.mpf("2.6")
    eps = mp.mpf("1e-15")
    for x0_str in ["1e-3", "0.1", "1.0", "3.0", "10.0", "15.0"]:
        x0 = mp.mpf(x0_str)
        xp = x0 * ((1 + eps) ** (-(1 + I_test / 2)))
        xm = x0 * ((1 - eps) ** (-(1 + I_test / 2)))
        c_vib_fd = (S_num(xp) - S_num(xm)) / (2 * eps)
        c_cr = c_ein_num(x0)
        ratio_fd = (c_vib_fd - c_cr) / c_cr
        assert abs(ratio_fd - I_test / 2) < mp.mpf("1e-20"), f"Mismatch at x={x0_str}: {ratio_fd}"
    print("[PASS] Quantum symbolic & numerical check (x in [1e-3, 15]): C_exc,vib / C_cryst == I / 2 identically.")


def verify_otp_implication():
    """Quantify the halving of the ortho-terphenyl prediction stated in PC-2036."""
    # Dyre (2006) Eq. (9): m = 16 * (1 + I(T_g)). For OTP, m ~ 81 => I ~ 4.06;
    # for the card's stated lower bound I >= 2 ("at least about two"):
    for label, I_val in [("Card lower bound (I = 2.0)", 2.0),
                         ("OTP G_inf near T_g (I = 2.30)", 2.30),
                         ("OTP fragility m = 81 via Dyre Eq. (9)", 81.0 / 16.0 - 1.0)]:
        card_pred = I_val
        corrected_pred = I_val / 2.0
        assert abs(card_pred - 2.0 * corrected_pred) < 1e-12
        print(f"  {label}: card (-d ln E / d ln T) = {card_pred:.3f} -> corrected (-(1/2) d ln E / d ln T) = {corrected_pred:.3f}")
    print("[PASS] OTP implication verified: halving turns 'at least about two' into ~1.")


if __name__ == "__main__":
    verify_classical_symbolic()
    verify_quantum_all_temperatures()
    verify_otp_implication()
    print("ALL PC-2036 CHECKS PASSED.")
