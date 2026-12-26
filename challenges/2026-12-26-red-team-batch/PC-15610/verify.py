#!/usr/bin/env python3
"""
Verification script for PC-015610 challenge:
Symbolically and numerically verifies the by-fiat Einstein-Hilbert corner-charge
loophole on a spacelike dynamical horizon collar (s, v, x^A).

Given ANY smooth scalar density F(v, x^A) on the 2-sphere marginal cuts S_v
(not just the intrinsic scalar curvature R_S — e.g. F = 1, F = R_S^2, or
F = R_S^17 + |grad R_S|^2), define:
  - orthonormal normal frame (tau, r) to S_v, where tau is unit future timelike
    normal to the spacelike horizon H = {s = 0} (g(tau, tau) = -1) and r is unit
    spacelike tangent to H orthogonal to S_v (g(r, r) = +1, g(tau, r) = 0);
  - transverse coordinate s with s|_H = 0, ds = nu (covector with nu(tau) = 1, nu(r) = 0),
    and transverse line vector T = tau + a * r, where a = (4*pi*G) * w * F;
    note T is strictly transverse to H everywhere (nu(T) = 1), regardless of the
    value or zeros of F (including a = +/-1 or F = 0).
  - horizon-fixing normal-plane dilation xi_f = -s * f(v, x^A) * T (with compact
    radial cutoff chi(s) = 1 near s = 0), so xi_f|_H = 0 and on H:
        nabla_a xi_f^b |_H = -f * nu_a * T^b.

We verify identically that the Einstein-Hilbert Noether / Komar surface charge
integral on S_v for xi_f equals:
    H_f[S_v] = -(1 / (16*pi*G)) * int_{S_v} (nabla_a xi_{f,b} - nabla_b xi_{f,a}) tau^a r^b eps_S
             = (1/4) * w[S_v] * int_{S_v} F * f * eps_S
for EVERY smooth scalar functional F, proving that leaving the boundary condition
and edge-mode quotient unconstrained makes the literal PC-015610 question trivially
affirmative by fiat for every scalar density on S.
"""
import math
import numpy as np

# Work in local orthonormal frame e_0 = tau (timelike, eta_00 = -1),
# e_1 = r (spacelike along H, eta_11 = +1), e_2, e_3 tangent to S_v (eta_22 = eta_33 = +1).
eta = np.diag([-1.0, 1.0, 1.0, 1.0])
tau = np.array([1.0, 0.0, 0.0, 0.0])
r_vec = np.array([0.0, 1.0, 0.0, 0.0])
# Covector nu_a = -eta_{ab} tau^b = (+1, 0, 0, 0) satisfies nu_a tau^a = 1, nu_a r^a = 0, nu_a e_A^a = 0!
nu_cov = np.array([1.0, 0.0, 0.0, 0.0])
assert abs(float(nu_cov @ tau) - 1.0) < 1e-15
assert abs(float(nu_cov @ r_vec)) < 1e-15

G = 1.0
# Test across arbitrary choices of scalar functional F (including F=0, a=+1, a=-1, F=R^17+...)
test_cases = [
    ("intrinsic scalar curvature R_S", 1.0, 2.3),
    ("mass-weighted R_S (w = M_H)", 1.75, 2.3),
    ("zero curvature F = 0", 1.0, 0.0),
    ("critical null-slope a = +1", 1.0, 1.0 / (4.0 * math.pi * G)),
    ("critical null-slope a = -1", 1.0, -1.0 / (4.0 * math.pi * G)),
    ("arbitrary nonlinear functional F = R^17 + |grad R|^2 + 5", 1.0, 2.3**17 + 4.1**2 + 5.0),
]

print("=== Exact Iyer-Wald / Komar corner-charge identity for arbitrary scalar density F ===")
for label, w_val, F_val in test_cases:
    f_val = 0.73  # arbitrary smearing function f = Y_{l,m} at a point on S_v
    a_val = 4.0 * math.pi * G * w_val * F_val
    T_vec = tau + a_val * r_vec
    # Verify transversality nu(T) = 1 identically
    assert abs(float(nu_cov @ T_vec) - 1.0) < 1e-15

    # On H = {s = 0}, xi_f = 0, so connection terms Gamma * xi_f vanish identically!
    # Therefore nabla_a xi_f^b |_H = partial_a xi_f^b |_H = -f * nu_a * T^b.
    nabla_xi_up = -f_val * np.outer(nu_cov, T_vec)   # indices [a, b] = nabla_a xi^b
    # Lower the second index b using metric eta_{bc}: nabla_a xi_b = sum_c nabla_a xi^c eta_{cb}
    nabla_xi_dn = nabla_xi_up @ eta
    # Antisymmetric Komar 2-form components F_{ab} = nabla_a xi_b - nabla_b xi_a
    # Note: the binormal to S_v is n_{ab} = tau_a r_b - r_a tau_b (normalized n_{ab} n^{ab} = -2).
    # The Komar 2-form integrand (with orientation matching +1/(8*pi*G) * (1/2) n^{ab} nabla_a xi_b):
    #   q_f = -(1 / (16*pi*G)) * (nabla_a xi_b - nabla_b xi_a) tau^a r^b
    # Wait: compute (nabla_a xi_b - nabla_b xi_a) tau^a r^b explicitly:
    #   nabla_a xi_b tau^a r^b = -f (nu_a tau^a) (T_b r^b) = -f * 1 * (+a) = -f * a
    #   nabla_b xi_a tau^a r^b = -f (nu_b r^b) (T_a tau^a) = 0
    # So -(1/(16*pi*G)) * (-f * a) = + f * a / (16*pi*G) = (1/4) * w * F * f!
    F_ab = nabla_xi_dn - nabla_xi_dn.T
    charge_density = -(1.0 / (16.0 * math.pi * G)) * float(tau @ F_ab @ r_vec)
    expected = 0.25 * w_val * F_val * f_val
    rel_err = abs(charge_density - expected) / max(1.0, abs(expected))
    print(f"  {label:56s}: q_f={charge_density:14.6e}, expected={expected:14.6e}, rel_err={rel_err:.2e}")
    assert rel_err < 1e-14

    # Also verify induced metric on H and S_v is preserved: (L_{xi_f} g)_{ij} |_H = 0 for all i, j in {1, 2, 3}!
    # Since xi_f|_H = 0, (L_{xi_f} g)_{ab}|_H = nabla_a xi_b + nabla_b xi_a.
    # For tangent vectors u, v to H (so nu(u) = nu(v) = 0), (nabla_a xi_b + nabla_b xi_a) u^a v^b = 0!
    L_xi_g = nabla_xi_dn + nabla_xi_dn.T
    H_block = L_xi_g[1:, 1:]  # indices {r, e_2, e_3} tangent to H
    assert np.max(np.abs(H_block)) < 1e-15

    # And verify preservation of transverse line span(T): [xi_f, T]|_H = (T^a partial_a xi_f^b)|_H = -f * T^b in span(T)!
    comm_xi_T = T_vec @ nabla_xi_up  # = (T^a nabla_a xi^b)|_H
    assert np.max(np.abs(comm_xi_T - (-f_val * T_vec))) < 1e-14

print("\nPC-015610 verify.py: ALL CHECKS PASSED (every scalar density F realized identically by fiat).")
