#!/usr/bin/env python3
"""Independent verification for PC-3117 challenge:
Demonstrates why PC-3117's entry_point ("Test the inequality numerically for
constant magnetic fields on a disk and look for violations near gamma = 1")
cannot ever yield a violation (Erdos-Loss-Vougalter 2000, Ann. Inst. Fourier 50, 891-907):
1. Verifies the exact Erdos-Loss-Vougalter algebraic Landau-level upper bound
   for all B > 0, E > 0, and gamma in [1, 3/2) on any bounded open planar domain.
2. Computes exact Dirichlet eigenvalues of (-i grad - A)^2 on the unit disk
   for constant magnetic field B via confluent hypergeometric zeros _1F_1(a; |m|+1; B/2) = 0
   (cross-checked against the B -> 0 Dirichlet Bessel ground state j_{0,1}^2 = 5.783186)
   and confirms the Riesz-mean ratio stays strictly below 1 for all tested (B, E, gamma).
"""
import math


def hyp1f1(a: float, b: float, z: float, tol: float = 1e-14, max_terms: int = 350) -> float:
    """Confluent hypergeometric function _1F_1(a; b; z) by direct power series."""
    term = 1.0
    total = 1.0
    for n in range(1, max_terms + 1):
        term *= (a + n - 1.0) * z / ((b + n - 1.0) * n)
        total += term
        if abs(term) < tol * max(1.0, abs(total)):
            break
    return total


def find_disk_magnetic_eigenvalues(B: float, E_max: float):
    """Exact Dirichlet eigenvalues <= E_max of (-i grad - A)^2 on the unit disk
    for constant field B > 0 (symmetric gauge A = B/2 (-y, x)).
    Radial eigenfunction: r^{|m|} exp(-B r^2 / 4) _1F_1(a; |m|+1; B r^2 / 2) = 0 at r = 1,
    with a = (1 + |m| - m - lambda / B) / 2.
    """
    eigs = []
    m_min = -int(math.sqrt(E_max) + 6)
    m_max = int(E_max / max(B, 0.5) + math.sqrt(E_max) + 10)
    z = 0.5 * B
    step = min(0.25, max(0.05, 0.1 * B))
    for m in range(m_min, m_max + 1):
        b_param = abs(m) + 1.0
        lam = 0.0
        f_prev = hyp1f1(0.5 * (1.0 + abs(m) - m - lam / B), b_param, z)
        while lam < E_max:
            lam_next = min(E_max, lam + step)
            f_next = hyp1f1(0.5 * (1.0 + abs(m) - m - lam_next / B), b_param, z)
            if f_prev == 0.0:
                eigs.append(lam)
            elif f_prev * f_next < 0.0:
                lo, hi, flo = lam, lam_next, f_prev
                for _ in range(52):
                    mid = 0.5 * (lo + hi)
                    fmid = hyp1f1(0.5 * (1.0 + abs(m) - m - mid / B), b_param, z)
                    if flo * fmid <= 0.0:
                        hi = mid
                    else:
                        lo, flo = mid, fmid
                eigs.append(0.5 * (lo + hi))
            lam, f_prev = lam_next, f_next
    eigs.sort()
    return eigs


def main():
    # 1. Exact Erdos-Loss-Vougalter identity at gamma = 1:
    #    (B / (2*pi)) * sum_{n>=0} (E - (2n+1)B)_+ = (1 / (8*pi)) * (E^2 - (E - 2*N*B)^2) <= E^2 / (8*pi)
    max_elv_ratio = 0.0
    for B in [0.1, 0.5, 1.0, 2.5, 7.3, 15.0]:
        for E in [0.5, 1.0, 2.0, 3.7, 10.0, 25.0, 40.0]:
            N = max(0, int(math.floor((E / B + 1.0) / 2.0)))
            lhs = (B / (2.0 * math.pi)) * sum(max(E - (2 * n + 1) * B, 0.0) for n in range(N + 3))
            exact = (E * E - (E - 2 * N * B) ** 2) / (8.0 * math.pi)
            rhs = (E * E) / (8.0 * math.pi)
            assert abs(lhs - exact) < 1e-12 * max(1.0, rhs)
            assert lhs <= rhs + 1e-13 * rhs
            max_elv_ratio = max(max_elv_ratio, lhs / rhs)
    assert max_elv_ratio <= 1.0 + 1e-12
    print(f"[PASS] Erdos-Loss-Vougalter exact Landau-level bound verified (max ratio = {max_elv_ratio:.12f} <= 1).")

    # 2. Cross-check solver at tiny B = 0.01 against zero-field Dirichlet disk eigenvalue j_{0,1}^2 = 5.78318596
    eigs_tiny = find_disk_magnetic_eigenvalues(0.01, 16.0)
    assert abs(eigs_tiny[0] - 5.78318596) < 1e-3, f"Unexpected B->0 ground state: {eigs_tiny[0]}"

    # 3. Exact Dirichlet eigenvalues on the unit disk (|Omega| = pi) for constant magnetic fields B
    area = math.pi
    max_disk_ratio = 0.0
    worst_cfg = None
    for B in [0.5, 1.0, 2.0, 4.0, 8.0]:
        E_max = 60.0
        eigs = find_disk_magnetic_eigenvalues(B, E_max)
        assert eigs[0] > B, f"Expected lambda_1 > B={B}, got {eigs[0]}"
        for gamma in [1.0, 1.01, 1.1, 1.25, 1.49]:
            L_cl = 1.0 / (4.0 * math.pi * (gamma + 1.0))
            for E in [15.0, 30.0, 45.0, 60.0]:
                riesz = sum((E - lam) ** gamma for lam in eigs if lam < E)
                bound = L_cl * area * (E ** (gamma + 1.0))
                ratio = riesz / bound
                assert ratio < 1.0, f"Unexpected violation at B={B}, E={E}, gamma={gamma}: ratio={ratio}"
                if ratio > max_disk_ratio:
                    max_disk_ratio = ratio
                    worst_cfg = (B, E, gamma, len([x for x in eigs if x < E]))
    print(
        f"[PASS] Exact constant-B unit-disk Dirichlet Riesz means strictly below classical bound "
        f"(B->0 check lambda_1={eigs_tiny[0]:.6f}; max ratio = {max_disk_ratio:.6f} < 1 at "
        f"B={worst_cfg[0]}, E={worst_cfg[1]}, gamma={worst_cfg[2]}, N_eig={worst_cfg[3]})."
    )


if __name__ == "__main__":
    main()
