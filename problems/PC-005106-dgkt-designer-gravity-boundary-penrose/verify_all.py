# Corrected thermal calculation. The gravitational comparison scale is an input.
import math
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

def E0_GN(sigma: float) -> float:
    s = abs(float(sigma))
    if s == 0.0:
        return 0.0
    M = max(1500, int(35 * s))
    l = np.arange(1, M + 1, dtype=float)
    terms = s**4 / (4.0 * (l * l + 0.5 * s * s + l * np.sqrt(l * l + s * s)))
    u = s / M
    tail_int = (M**3 / 3.0) * (
        (3.0 / 8.0) * u**4 - (1.0 / 16.0) * u**6 + (3.0 / 128.0) * u**8 - (3.0 / 256.0) * u**10
    )
    return float(s * s + 4.0 * (np.sum(terms) - 0.5 * terms[-1] + tail_int))


def thermal_GN(sigma: float, T: float) -> tuple[float, float]:
    s = abs(float(sigma))
    if T <= 0.0:
        return 0.0, 0.0
    Lmax = max(200, int(45.0 * T + 2.0 * s))
    l = np.arange(1, Lmax + 1, dtype=float)
    w = np.sqrt(l * l + s * s)
    x = w / T
    xc = np.minimum(x, 500.0)
    occ = np.where(x > 500.0, 0.0, 1.0 / (np.exp(xc) + 1.0))
    log1p = np.where(x > 500.0, 0.0, np.log1p(np.exp(-xc)))
    return float(8.0 * np.sum(l * w * occ)), float(8.0 * np.sum(l * (log1p + x * occ)))


def S_micro_GN(E_target: float, sigma: float, lam: float) -> tuple[float, float, float]:
    Evac = E0_GN(sigma) + (4.0 / 3.0) * lam * (sigma**3)
    Eth_req = E_target - Evac
    if Eth_req <= 0.0:
        return 0.0, 0.0, Evac
    T_hi = max(1.0, (Eth_req / 6.0) ** (1.0 / 3.0) + abs(sigma))
    while thermal_GN(sigma, T_hi)[0] < Eth_req:
        T_hi *= 2.0
    T_sol = brentq(lambda T: thermal_GN(sigma, T)[0] - Eth_req, 1e-6, T_hi, xtol=1e-10)
    _, S_val = thermal_GN(sigma, T_sol)
    return S_val, T_sol, Evac


def suite_6_gross_neveu_qft() -> None:
    print("\n" + "=" * 72)
    print("SUITE 6: Microscopic 3D Large-N Critical Gross-Neveu CFT on R x S^2")
    print("=" * 72)
    # 6a. Exact vacuum energy E_0(sigma)/N: small-sigma = sigma^2, large-sigma = 4/3 |sigma|^3 + |sigma|/3
    e_sm = E0_GN(0.01)
    assert abs(e_sm / (0.01**2) - 1.0) < 1e-3
    for s_val in [0.1, 0.5, 1.0, 5.0, 25.0, 100.0]:
        ev = E0_GN(s_val)
        assert ev > (4.0 / 3.0) * s_val**3, "Expected E_0(sigma) > (4/3)|sigma|^3 strictly!"
    e_100 = E0_GN(100.0)
    assert abs((e_100 - (4.0 / 3.0) * 100.0**3) - (100.0 / 3.0)) < 1e-3
    print(f"  E_0(0.01)/0.01^2 = {e_sm/1e-4:.8f} (limit 1.0); "
          f"E_0(100) - (4/3)*100^3 = {e_100 - (4.0/3.0)*100**3:.6f} (leading correction 100/3 = 33.333333)")

    # 6b. Microcanonical entropy comparison at E/N = 20.0 across a grid of boundary couplings:
    E_fix = 20.0
    S0, T0, _ = S_micro_GN(E_fix, 0.0, 0.0)
    print(f"  Uncondensed (sigma=0) at E/N={E_fix:.1f}: S_0/N = {S0:.6f} (T_0 = {T0:.6f})")

    for label, lam, expect_safe in [
        ("lam=0", 0.0, True),
        ("lam=0.8", 0.8, True),
        ("lam=1.0", 1.0, True),
        ("lam=1.1", 1.1, False),
    ]:
        ratios = []
        for sig in [-1.0, -2.0, -4.0, -8.0, -12.0]:
            Sv, _, _ = S_micro_GN(E_fix, sig, lam)
            ratios.append(Sv / S0)
        print("ratios (negative energy budget marked by zero)",ratios)
        max_r = max(ratios)
        if expect_safe:
            assert max_r < 1.0, f"Expected S(E,sigma)/S_0 < 1 for {label}!"
        else:
            assert max_r > 1.0, f"Expected S(E,sigma)/S_0 >> 1 violation for {label}!"
        print(f"  {label:20s}: max(S/S_0) over five listed samples = {max_r:.6f} "
              f"({'NO GAIN' if expect_safe else 'GAIN'})")

    # 6c. Negative-energy finite-entropy states in a supercritical boundary example:
    lam_hi = 1.1
    S_zero, T_zero, _ = S_micro_GN(0.0, -8.0, lam_hi)
    S_neg, T_neg, _ = S_micro_GN(-10.0, -8.0, lam_hi)
    assert S_zero > 20.0 and S_neg > 20.0
    print(f"  Supercritical E<=0 states (lam={lam_hi:.6f}, sigma=-8): "
          f"E=0 => S/N={S_zero:.4f} (T={T_zero:.4f}); E=-10N => S/N={S_neg:.4f} (T={T_neg:.4f})")

    # 6d. Asymptotic scaling law T/|sigma| -> tau_*(lam), S/(N*sigma^2) -> 8*Phi_S(tau_*):
    def Phi_E(tau: float) -> float:
        return quad(lambda x: x * math.sqrt(x * x + 1.0) / (math.exp(math.sqrt(x * x + 1.0) / tau) + 1.0),
                    0.0, 50.0 * tau, epsabs=1e-11, epsrel=1e-10)[0]

    def Phi_S(tau: float) -> float:
        def f_int(x: float) -> float:
            w = math.sqrt(x * x + 1.0); u = w / tau
            return x * (math.log1p(math.exp(-u)) + u / (math.exp(u) + 1.0))
        return quad(f_int, 0.0, 50.0 * tau, epsabs=1e-11, epsrel=1e-10)[0]

    tau_star = brentq(lambda t: Phi_E(t) - (lam_hi - 1.0) / 6.0, 0.05, 5.0, xtol=1e-10)
    phi_s_val = Phi_S(tau_star)
    S_40, T_40, _ = S_micro_GN(E_fix, -40.0, lam_hi)
    assert abs(T_40 / 40.0 - tau_star) / tau_star < 1e-3
    assert abs(S_40 / 1600.0 - 8.0 * phi_s_val) / (8.0 * phi_s_val) < 1e-3

    # 6e. Normalization-independent CFT invariant matching J = A_3 * sqrt(c_th) / A_2^{3/2}:
    zeta3 = 1.2020569031595942
    f0=9*math.sqrt(zeta3)/math.pi**3
    print('J, single sector crossover, open lower and closed upper fraction limits',4*math.sqrt(2*zeta3),f0,f0**2,(f0/.8)**2)
    assert f0<.8
    for p in [1.,.125]:
        G=1.
        N=(16*math.pi**3/(9*G))/(18*zeta3)
        scale=(1/(2*math.pi*G*p*N))**.5
        assert abs(4/3*p*N*scale**3*6*G-f0/math.sqrt(p))<1e-12
    print('tau and limiting scaled entropy at lambda=1.1',tau_star,8*phi_s_val)
    print('PASS')

if __name__=="__main__":
    suite_6_gross_neveu_qft()
    # High-temperature entropy from the direct discrete sum
    a=thermal_GN(0,100.)[1]/100**2
    assert abs(a-18*1.2020569031595942)<1e-4
    print("S/(N T^2) at T=100",a)
