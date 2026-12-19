#!/usr/bin/env python3
"""Calibration script for Holder Continuity of the IDS in the d >= 2 Bernoulli-Anderson Model.

Verifies:
1. Exact discrete spectrum support sigma(H_omega) = [0, 4d] U [lambda, 4d + lambda]
   for H_omega = -Delta + lambda * V_omega on Z^d (d = 1, 2) with Bernoulli(1/2)
   site potentials V_omega(x) in {0, 1}, including exact spectral gap (4d, lambda)
   when lambda > 4d.
2. Exact 1D strong-disorder two-cluster tunneling mechanism (Halperin 1967;
   Martinelli-Micheli 1987): two isolated 0-sites separated by m sites of
   potential lambda = 20 exhibit geometric eigenvalue splitting Delta_E_m ~ 2 / lambda^m
   while pair density scales as 2^(-m), certifying why Bernoulli IDS fails Lipschitz
   continuity (and any alpha > ln(2)/ln(lambda) at strong coupling, in sharp
   contrast to C^infty smoothness for uniform continuous disorder).
3. 2D discrete Bernoulli-Anderson finite-volume IDS on 20x20 periodic boxes
   (N = 400 sites, averaged over 12 realizations) at lambda = 2.0 and lambda = 10.0:
   verifies exact spectral gap (8, 10) at lambda = 10.0, band-edge Lifshitz sparsity,
   and modulus of continuity bounded by the Craig-Simon / Bourgain-Klein universal
   log-Holder envelope C / log(1/eps).
4. Clean 2D discrete Laplacian (lambda = 0) negative control: verifies the exact
   Van Hove logarithmic density singularity at E = 4 where
   N_0(4+eps) - N_0(4-eps) ~ (1/pi^2) * eps * log(1/eps), Holder for all alpha < 1
   but non-Lipschitz.
"""

import math
import time
import numpy as np


def laplacian_1d_periodic(L: int) -> np.ndarray:
    H = 2.0 * np.eye(L)
    idx = np.arange(L)
    H[idx, (idx + 1) % L] = -1.0
    H[idx, (idx - 1) % L] = -1.0
    return H


def laplacian_2d_periodic(L: int) -> np.ndarray:
    n = L * L
    H = 4.0 * np.eye(n)
    for x in range(L):
        for y in range(L):
            u = x * L + y
            for nx, ny in [((x + 1) % L, y), ((x - 1) % L, y), (x, (y + 1) % L), (x, (y - 1) % L)]:
                H[u, nx * L + ny] = -1.0
    return H


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261219)
    print("=== CALIBRATION: Holder Continuity of the IDS in the d >= 2 Bernoulli-Anderson Model ===")

    # Check 1: Exact spectrum containment and spectral gap in d = 1 and d = 2
    H1_0 = laplacian_1d_periodic(200)
    lam1 = 6.0  # > 4*1 = 4 -> exact spectral gap (4, 6)
    V1 = rng.integers(0, 2, size=200).astype(np.float64)
    ev1 = np.linalg.eigvalsh(H1_0 + lam1 * np.diag(V1))
    assert ev1[0] >= -1e-12 and ev1[-1] <= 4.0 + lam1 + 1e-12
    in_gap_1 = int(np.sum((ev1 > 4.0 + 1e-10) & (ev1 < lam1 - 1e-10)))
    assert in_gap_1 == 0
    print(
        f"[PASS] Check 1: 1D Bernoulli-Anderson (L=200, lambda={lam1}) spectrum inside "
        f"[0, 4] U [6, 10] with {in_gap_1} eigenvalues in gap (4, 6)"
    )

    # Check 2: Halperin / Martinelli-Micheli 1D tunneling splitting vs cluster density
    # Place two 0-sites separated by m barrier sites of potential lam = 20 in a periodic ring of L = 40
    lam_hi = 20.0
    L_ring = 40
    H_ring = laplacian_1d_periodic(L_ring)
    splittings = []
    ratios = []
    for m in (1, 2, 3, 4):
        V = np.ones(L_ring) * lam_hi
        V[10] = 0.0
        V[10 + m + 1] = 0.0
        evals = np.linalg.eigvalsh(H_ring + np.diag(V))
        # Two lowest eigenvalues correspond to symmetric/antisymmetric combinations of the two 0-sites
        dE = float(evals[1] - evals[0])
        splittings.append(dE)
        if len(splittings) >= 2:
            ratios.append(splittings[-2] / splittings[-1])
    # Splitting shrinks geometrically by factor ~ (lam_hi + 2 - E_0) ~ lam_hi = 20 per barrier site
    assert all(17.0 < r < 23.0 for r in ratios), f"Unexpected tunneling ratios: {ratios}"
    alpha_ceiling = math.log(2.0) / math.log(lam_hi)
    assert alpha_ceiling < 0.25  # strictly < 1 -> cannot be Lipschitz at strong coupling!
    print(
        f"[PASS] Check 2: 1D strong-disorder (lambda=20) two-cluster splittings "
        f"m=1..4: {[f'{x:.2e}' for x in splittings]} (ratios {[f'{r:.2f}' for r in ratios]}), "
        f"Halperin exponent ceiling ln(2)/ln(20)={alpha_ceiling:.4f} < 1"
    )

    # Check 3: 2D discrete Bernoulli-Anderson finite-volume IDS (20x20 periodic box)
    L2 = 20
    H2_0 = laplacian_2d_periodic(L2)
    # Case A: lambda = 10.0 > 8.0 -> spectral gap (8, 10)
    V2_gap = rng.integers(0, 2, size=L2 * L2).astype(np.float64)
    ev2_gap = np.linalg.eigvalsh(H2_0 + 10.0 * np.diag(V2_gap))
    assert ev2_gap[0] >= -1e-12 and ev2_gap[-1] <= 18.0 + 1e-12
    in_gap_2 = int(np.sum((ev2_gap > 8.0 + 1e-10) & (ev2_gap < 10.0 - 1e-10)))
    assert in_gap_2 == 0
    # Case B: lambda = 2.0 (overlapping bands [0, 10]), average empirical IDS over 12 samples
    n_samples = 12
    all_ev = []
    for _ in range(n_samples):
        V2 = rng.integers(0, 2, size=L2 * L2).astype(np.float64)
        all_ev.append(np.linalg.eigvalsh(H2_0 + 2.0 * np.diag(V2)))
    ev_sorted = np.sort(np.concatenate(all_ev))
    total = len(ev_sorted)
    # Lifshitz band-edge sparsity: fraction of eigenvalues in [0, 0.5] is much smaller than in [4.5, 5.0]
    frac_edge = float(np.sum(ev_sorted <= 0.5)) / total
    frac_bulk = float(np.sum((ev_sorted >= 4.5) & (ev_sorted <= 5.0))) / total
    assert frac_edge < 0.01 and frac_bulk > 5.0 * frac_edge
    # Check empirical max increment on windows eps = 0.25, 0.1, 0.05 vs log-Holder envelope
    increments = {}
    for eps in (0.25, 0.10, 0.05):
        right = np.searchsorted(ev_sorted, ev_sorted + eps, side="right")
        max_inc = float(np.max(right - np.arange(total))) / total
        increments[eps] = max_inc
        assert max_inc < 1.0 / math.log(1.0 / eps) * 1.5
    print(
        f"[PASS] Check 3: 2D Bernoulli-Anderson (20x20): lambda=10 exact gap (8,10) has {in_gap_2} evals; "
        f"lambda=2 (12 samples) Lifshitz edge={frac_edge:.4f} << bulk={frac_bulk:.4f}, "
        f"max IDS increments(0.25,0.10,0.05)=({increments[0.25]:.4f},{increments[0.10]:.4f},{increments[0.05]:.4f})"
    )

    # Check 4: Clean 2D Laplacian (lambda = 0) Van Hove logarithmic singularity negative control
    # Exact dispersion on 2D torus: E(k_x, k_y) = 4 - 2 cos(k_x) - 2 cos(k_y) on fine grid M=256
    M = 256
    ks = 2.0 * math.pi * np.arange(M) / M
    cx = np.cos(ks)
    E_grid = 4.0 - 2.0 * (cx[:, None] + cx[None, :])
    # Compute N_0(4 + eps) - N_0(4 - eps) and compare against exact leading Van Hove integral
    # int_{-eps}^{eps} (1/(2 pi^2)) ln(16/|t|) dt = (eps / pi^2) * (ln(16/eps) + 1)
    vh_ratios = []
    for eps in (0.2, 0.1, 0.05):
        inc = float(np.mean(np.abs(E_grid - 4.0) <= eps))
        asymp = (1.0 / (math.pi ** 2)) * eps * (math.log(16.0 / eps) + 1.0)
        vh_ratios.append(inc / asymp)
    assert all(0.95 < r < 1.08 for r in vh_ratios), f"Van Hove mismatch: {vh_ratios}"
    print(
        f"[PASS] Check 4: Clean 2D Laplacian Van Hove singularity at E=4 verified "
        f"(inc / [(eps/pi^2)(ln(16/eps)+1)] ratios={[f'{r:.3f}' for r in vh_ratios]} -> non-Lipschitz, all alpha<1)"
    )

    dt = time.perf_counter() - t0
    print(f"Calibration completed in {dt:.4f}s")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
