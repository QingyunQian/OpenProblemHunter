#!/usr/bin/env python3
"""
Verification script for PC-10095 challenge:
Dimensional inconsistency and non-vanishing trace of the stated "traceless nematic tensor"
Q'(rho) in the 3D active Brownian sphere hydrodynamic model (transcribed from arXiv:2502.09069
Eqs. (1f)/(S1f)).
"""
from fractions import Fraction
import math
import numpy as np


def dim_add(d1, d2):
    assert d1 == d2, f"Dimension mismatch in sum: {d1} vs {d2}"
    return d1


def dim_mul(d1, d2):
    return tuple(a + b for a, b in zip(d1, d2))


def dim_div(d1, d2):
    return tuple(a - b for a, b in zip(d1, d2))


def dim_pow(d, p):
    return tuple(a * p for a in d)


def check_dimensional_analysis():
    """
    Dimensions represented as (L, T, M) exponents in 3D (d = 3).
    """
    L = (Fraction(1), Fraction(0), Fraction(0))
    T = (Fraction(0), Fraction(1), Fraction(0))
    M = (Fraction(0), Fraction(0), Fraction(1))

    dim_rho = dim_pow(L, -3)                  # number density: L^-3
    dim_U0 = dim_div(L, T)                    # swimming speed: L T^-1
    dim_grad = dim_pow(L, -1)                 # nabla: L^-1
    dim_lap = dim_pow(L, -2)                  # nabla^2: L^-2
    dim_stress = dim_div(M, dim_mul(L, dim_pow(T, 2)))  # pressure/stress: M L^-1 T^-2

    # In the active stress expansion sigma^act = -p^act I + a(rho)(lap rho) I + b(rho)(grad rho)(grad rho),
    # all three stress terms necessarily share the exact same physical dimension [p^act] = [sigma^act].
    dim_p_act = dim_stress
    dim_a_lap_rho = dim_stress
    dim_b_grad_rho_sq = dim_stress

    dim_a = dim_div(dim_a_lap_rho, dim_mul(dim_lap, dim_rho))
    dim_b = dim_div(dim_b_grad_rho_sq, dim_pow(dim_mul(dim_grad, dim_rho), 2))

    # Card's noise correlator:
    # <eta^act(r,t) eta^act(r',t')> = 2 (k_B T^act / zeta_d) [rho I - (3/2) Q'(rho)] delta(t-t') delta(r-r')
    # Adding rho I and -(3/2) Q'(rho) requires [Q'(rho)]_required == [rho] == L^-3.
    dim_Q_required = dim_rho

    # Card's explicit definition:
    # Q'(rho) = [rho U_0 / (3 p^act(rho))] * [-a(rho) lap(rho) I - b(rho) (grad rho)(grad rho)]
    bracket_dim = dim_add(
        dim_mul(dim_a, dim_mul(dim_lap, dim_rho)),
        dim_mul(dim_b, dim_pow(dim_mul(dim_grad, dim_rho), 2)),
    )
    dim_Q_defined = dim_mul(dim_div(dim_mul(dim_rho, dim_U0), dim_p_act), bracket_dim)
    dim_ratio = dim_div(dim_Q_defined, dim_Q_required)

    print("=== Check 1: Dimensional Analysis in d = 3 (exponents of L, T, M) ===")
    print(f"  [rho] (required for Q' in [rho I - (3/2) Q']) = {dim_Q_required}")
    print(f"  [Q'_card] from stated formula                  = {dim_Q_defined}")
    print(f"  [Q'_card] / [rho]                              = {dim_ratio}  (speed L^1 T^-1, NOT dimensionless!)")

    assert dim_Q_required == (Fraction(-3), Fraction(0), Fraction(0))
    assert dim_Q_defined == (Fraction(-2), Fraction(-1), Fraction(0))
    assert dim_ratio == dim_U0, "Expected mismatch to be exactly one factor of velocity L T^-1"
    assert dim_Q_defined != dim_Q_required

    # Verify the source-consistent scaling (Langford & Omar, arXiv:2308.08531):
    # Dividing by an additional swimming speed factor U_bar(rho) (as in p^act = zeta_d rho U_0 U_bar / 6)
    # restores [Q'] = L^-3.
    dim_Q_corrected = dim_div(dim_Q_defined, dim_U0)
    assert dim_Q_corrected == dim_Q_required
    print(f"  [Q'_card / U_bar] (restoring missing speed)    = {dim_Q_corrected} == [rho] (consistent)")


def check_nonzero_trace():
    """
    Evaluate the card's stated tensor
        Q'(rho) = [rho U_0 / (3 p^act(rho))] * [-a(rho) (lap rho) I - b(rho) (grad rho)(grad rho)]
    on an explicit smooth, strictly positive 3D density profile rho(x,y,z) = rho0 + eps * cos(k x).
    """
    rho0 = 1.0
    eps = 0.2
    k = 1.5
    U0 = 2.0
    p_act = 1.3
    a_coef = 0.7
    b_coef = 0.5
    I3 = np.eye(3)

    def Q_card_at(x):
        rho = rho0 + eps * math.cos(k * x)
        grad_rho = np.array([-eps * k * math.sin(k * x), 0.0, 0.0])
        lap_rho = -eps * (k ** 2) * math.cos(k * x)
        pref = (rho * U0) / (3.0 * p_act)
        mat = -a_coef * lap_rho * I3 - b_coef * np.outer(grad_rho, grad_rho)
        return pref * mat

    print("\n=== Check 2: Trace of Allegedly 'Traceless Nematic Tensor' Q'(rho) in d = 3 ===")
    # 2a. Density crest x = 0: grad rho = 0, lap rho = -eps k^2 < 0
    Q_crest = Q_card_at(0.0)
    tr_crest = float(np.trace(Q_crest))
    tr_crest_exact = ((rho0 + eps) * U0 / p_act) * a_coef * eps * (k ** 2)
    print(f"  At x = 0 (crest, grad rho = 0):    Tr(Q') = {tr_crest:+.8f} (exact: {tr_crest_exact:+.8f})")
    assert math.isclose(tr_crest, tr_crest_exact, rel_tol=1e-12)
    assert tr_crest > 0.5

    # 2b. Inflection point x = pi/(2k): lap rho = 0, |grad rho|^2 = eps^2 k^2 > 0
    Q_infl = Q_card_at(math.pi / (2.0 * k))
    tr_infl = float(np.trace(Q_infl))
    tr_infl_exact = -(rho0 * U0 / (3.0 * p_act)) * b_coef * (eps ** 2) * (k ** 2)
    print(f"  At x = pi/(2k) (lap rho = 0):      Tr(Q') = {tr_infl:+.8f} (exact: {tr_infl_exact:+.8f})")
    assert math.isclose(tr_infl, tr_infl_exact, rel_tol=1e-12)
    assert tr_infl < -1e-3

    # 2c. Generic point x = 0.4: both terms contribute and trace is nonzero
    Q_gen = Q_card_at(0.4)
    tr_gen = float(np.trace(Q_gen))
    print(f"  At x = 0.4 (generic point):        Tr(Q') = {tr_gen:+.8f}")
    assert abs(tr_gen) > 0.1

    # 2d. Verify algebraic identity: taking the traceless part in d = 3 eliminates a(rho) (lap rho) I identically!
    def traceless_part(M):
        return M - (np.trace(M) / 3.0) * I3

    for x_val in [0.0, 0.4, math.pi / (2.0 * k)]:
        rho = rho0 + eps * math.cos(k * x_val)
        grad_rho = np.array([-eps * k * math.sin(k * x_val), 0.0, 0.0])
        lap_rho = -eps * (k ** 2) * math.cos(k * x_val)
        raw = -a_coef * lap_rho * I3 - b_coef * np.outer(grad_rho, grad_rho)
        tl = traceless_part(raw)
        tl_no_a = -b_coef * (np.outer(grad_rho, grad_rho) - (np.dot(grad_rho, grad_rho) / 3.0) * I3)
        assert np.allclose(tl, tl_no_a, atol=1e-14)
    print("  Verified: traceless part of [-a(lap rho)I - b(grad rho)(grad rho)] is independent of a(rho).")


if __name__ == "__main__":
    check_dimensional_analysis()
    check_nonzero_trace()
    print("\nALL CHECKS PASSED: PC-10095 dimensional error and non-zero trace certified.")
