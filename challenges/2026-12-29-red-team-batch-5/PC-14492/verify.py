#!/usr/bin/env python3
"""
Verification script for PC-14492 challenge:
Certifies the internal signature contradiction in PC-14492's statement:
  "on the Poincare patch of Euclidean AdS4, ds^2 = z^{-2}(eta_{mu nu} dx^mu dx^nu + dz^2)"
vs the posing source Gomez, Lipinski Jusinskas, Lipstein & Lopez-Arcos (arXiv:2606.23776),
which works in Lorentzian AdS4 with Minkowski boundary metric eta_{mu nu} = diag(-1, +1, +1).
"""
import numpy as np


def check_metric_signatures():
    z = 2.0
    # 1. Metric actually displayed in PC-14492 (and arXiv:2606.23776 Eq. (adsmetric)):
    #    ds^2 = z^{-2} (eta_{mu nu} dx^mu dx^nu + dz^2)
    g_lorentz_mostly_plus = (z ** -2) * np.diag([-1.0, 1.0, 1.0, 1.0])
    g_lorentz_mostly_minus = (z ** -2) * np.diag([1.0, -1.0, -1.0, 1.0])

    # 2. Metric of Euclidean AdS4 (hyperbolic 4-space H^4):
    #    ds^2 = z^{-2} (delta_{ij} dx^i dx^j + dz^2)
    g_euclidean = (z ** -2) * np.diag([1.0, 1.0, 1.0, 1.0])

    def signature(g):
        eigs = np.linalg.eigvalsh(g)
        n_pos = int(np.sum(eigs > 0))
        n_neg = int(np.sum(eigs < 0))
        return (n_pos, n_neg), float(np.linalg.det(g))

    sig_lp, det_lp = signature(g_lorentz_mostly_plus)
    sig_lm, det_lm = signature(g_lorentz_mostly_minus)
    sig_eu, det_eu = signature(g_euclidean)

    print("=== Check 1: Metric Signature & Determinant Comparison at z = 2 ===")
    print(f"  Card formula with eta = diag(-1,+1,+1): signature = {sig_lp}, det(g) = {det_lp:+.6f} (Lorentzian!)")
    print(f"  Card formula with eta = diag(+1,-1,-1): signature = {sig_lm}, det(g) = {det_lm:+.6f} (indefinite split (2,2)!)")
    print(f"  True Euclidean AdS4 (delta_{{ij}}):        signature = {sig_eu}, det(g) = {det_eu:+.6f} (Riemannian (4,0))")

    # Neither Minkowski convention for eta_{mu nu} gives a Euclidean (4,0) Riemannian metric!
    assert sig_lp == (3, 1) and det_lp < 0
    assert sig_lm == (2, 2) and det_lm > 0  # indefinite signature (2,2), NOT Euclidean (4,0)
    assert sig_eu == (4, 0) and det_eu > 0
    assert sig_lp != sig_eu and sig_lm != sig_eu

    # 3. Exhibit an explicit nonzero null vector for the card's displayed metric (impossible on Euclidean AdS4!)
    v_null = np.array([1.0, 1.0, 0.0, 0.0])  # dx^0 = dx^1 = 1, dx^2 = dz = 0
    ds2_card = float(v_null @ g_lorentz_mostly_plus @ v_null)
    ds2_eucl = float(v_null @ g_euclidean @ v_null)
    print(f"\n=== Check 2: Explicit Nonzero Null Vector v = (1, 1, 0, 0) ===")
    print(f"  g_card(v, v)      = {ds2_card:.6f}  (null / lightlike!)")
    print(f"  g_Euclidean(v, v) = {ds2_eucl:.6f}  (strictly positive)")
    assert abs(ds2_card) < 1e-15
    assert ds2_eucl > 0.0

    # 4. Show kinematic consequence for boundary momentum norm k^2 = g^{ij}_bdry k_i k_j:
    #    In Euclidean AdS4, k^2 = delta^{ij} k_i k_j > 0 for all nonzero real k in R^3,
    #    so bulk-to-boundary modes satisfy (d_z^2 - k^2) phi = 0 -> exp(-|k| z) (exponential decay).
    #    In Lorentzian AdS4 (eta = diag(-1,+1,+1)), timelike boundary momenta k = (omega, 0, 0) have
    #    k^2 = -omega^2 < 0, giving (d_z^2 + omega^2) phi = 0 -> exp(+-i omega z) (oscillatory modes!).
    k_timelike = np.array([2.0, 0.0, 0.0])
    k2_lorentz = float(k_timelike @ np.diag([-1.0, 1.0, 1.0]) @ k_timelike)
    k2_euclid = float(k_timelike @ np.eye(3) @ k_timelike)
    print(f"\n=== Check 3: Boundary Momentum Norm for k = (2, 0, 0) ===")
    print(f"  Lorentzian eta_{{mu nu}} k^mu k^nu = {k2_lorentz:+.1f} (< 0: oscillatory exp(+-i omega z))")
    print(f"  Euclidean delta_{{ij}} k^i k^j     = {k2_euclid:+.1f} (> 0: decaying exp(-|k| z))")
    assert k2_lorentz < 0 and k2_euclid > 0


if __name__ == "__main__":
    check_metric_signatures()
    print("\nALL CHECKS PASSED: PC-14492 Euclidean vs Lorentzian (eta_{mu nu}) contradiction certified.")
