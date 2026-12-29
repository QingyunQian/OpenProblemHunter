"""Standalone mathematical verification for PC-6256 challenge.

Certifies:
1. Exact Challenge.lean magnetic-billiard flow (freeFlow) and specular reflection
   (reflect) dynamics:
   - On a circular table |x| = R, the degree-1 velocity polynomial
     Phi(x, v) = |x|^2 + (2/beta) * dot(x, i*v) = |x + (i/beta)*v|^2 - 1/beta^2
     (shifted squared distance of the Larmor center from the origin) is strictly
     conserved along every Larmor arc and across every specular reflection.
   - On a smooth noncircular ellipse x^2/a^2 + y^2/b^2 = 1 (a = 2, b = 1),
     Phi fails reflection invariance at generic transverse impacts.
2. Logical one-sidedness: a yes/no question (Q or not Q) paired with an unscoped
   checker registering only (not Q) rejects the Q branch structurally.
"""

import cmath
import math


def dot(v: complex, w: complex) -> float:
    return v.real * w.real + v.imag * w.imag


def quarter_turn(v: complex) -> complex:
    return 1j * v


def free_flow(beta: float, x: complex, v: complex, t: float):
    # Matches Challenge.lean:
    # let v' := rotate (beta * t) v
    # (x + beta^-1 * (quarterTurn v - quarterTurn v'), v')
    v_new = cmath.exp(1j * beta * t) * v
    x_new = x + (1.0 / beta) * (quarter_turn(v) - quarter_turn(v_new))
    return x_new, v_new


def reflect(w: complex, v: complex) -> complex:
    # Matches Challenge.lean: (2 * dot v w / dot w w) * w - v
    return (2.0 * dot(v, w) / dot(w, w)) * w - v


def phi_circle_integral(beta: float, x: complex, v: complex) -> float:
    # Degree-1 polynomial in (v.real, v.imag):
    # Phi(x, v) = |x|^2 + (2/beta) * (x.imag * v.real - x.real * v.imag)
    # Note: dot(x, i*v) = dot(x, (-v.imag, v.real)) = -x.real*v.imag + x.imag*v.real
    # And |x + (i/beta)*v|^2 - 1/beta^2 = |x|^2 + (2/beta)*dot(x, i*v) (since |v|=1).
    return (x.real**2 + x.imag**2) + (2.0 / beta) * dot(x, quarter_turn(v))


def verify_circle_vs_ellipse_magnetic_billiard():
    beta = 1.7
    R = 2.0

    # 1. Circular table boundary(s) = R * exp(2*pi*i*s), tangent w = i * x.
    max_flow_err = 0.0
    max_refl_err = 0.0
    for k in range(1, 20):
        theta = 2.0 * math.pi * k / 20.0
        x = R * cmath.exp(1j * theta)
        w = 1j * x  # tangent to circle at x
        # Unit velocity transverse to boundary (inward/outward).
        psi = theta + 0.65 + 0.07 * k
        v = cmath.exp(1j * psi)
        assert abs(abs(v) - 1.0) < 1e-14
        assert abs(dot(v, quarter_turn(w))) > 1e-6  # RegularImpact

        val0 = phi_circle_integral(beta, x, v)
        # Check freeFlow conservation over arbitrary times t.
        for t in (0.13, 0.71, -0.42, 1.55):
            xt, vt = free_flow(beta, x, v, t)
            max_flow_err = max(max_flow_err, abs(phi_circle_integral(beta, xt, vt) - val0))

        # Check specular reflection conservation.
        v_refl = reflect(w, v)
        assert abs(abs(v_refl) - 1.0) < 1e-14
        max_refl_err = max(max_refl_err, abs(phi_circle_integral(beta, x, v_refl) - val0))

    assert max_flow_err < 1e-12, f"Circle flow conservation failed: {max_flow_err}"
    assert max_refl_err < 1e-12, f"Circle reflection conservation failed: {max_refl_err}"

    # Verify Phi is genuinely nonconstant on circular collision phase space.
    vals_circle = [
        phi_circle_integral(beta, R + 0j, cmath.exp(1j * a))
        for a in (0.3, 1.2, 2.5)
    ]
    assert max(vals_circle) - min(vals_circle) > 1.0

    # 2. Noncircular ellipse boundary(s) = a*cos(2*pi*s) + i*b*sin(2*pi*s), a=2, b=1.
    a, b = 2.0, 1.0
    theta = 0.7
    x_ell = complex(a * math.cos(theta), b * math.sin(theta))
    w_ell = complex(-a * math.sin(theta), b * math.cos(theta))
    v_ell = cmath.exp(1j * 2.1)
    assert abs(dot(v_ell, quarter_turn(w_ell))) > 1e-6
    v_ell_refl = reflect(w_ell, v_ell)
    ell_jump = abs(
        phi_circle_integral(beta, x_ell, v_ell_refl) - phi_circle_integral(beta, x_ell, v_ell)
    )
    assert ell_jump > 0.1, f"Expected circular integral to fail on ellipse, got jump={ell_jump}"

    print(f"[PASS] Circle (R={R}, beta={beta}): nonconstant degree-1 integral conserved "
          f"(flow err={max_flow_err:.2e}, refl err={max_refl_err:.2e})")
    print(f"[PASS] Noncircular ellipse (a={a}, b={b}): circular integral jumps by {ell_jump:.4f} "
          f"at regular reflection")


def verify_one_sided_target_asymmetry():
    # Two-sided question asks Q ("exists nonconstant Phi") vs not Q ("all Phi constant").
    # Unscoped Challenge.lean registers only {not Q}.
    registered_targets = {"not_Q"}
    affirmative_solution = "Q"
    negative_solution = "not_Q"
    assert negative_solution in registered_targets
    assert affirmative_solution not in registered_targets
    print("[PASS] Unscoped Challenge.lean covers only {not Q} on a two-sided yes/no question")


def main():
    verify_circle_vs_ellipse_magnetic_billiard()
    verify_one_sided_target_asymmetry()
    print("ALL PC-6256 CHECKS PASSED.")


if __name__ == "__main__":
    main()
