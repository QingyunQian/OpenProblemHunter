# Investigation & Verification Log — PC-004358

## Problem
- **ID:** `PC-004358` (`PC-4358`)
- **Title:** Exact finite-order real Grothendieck constants for vector dimension at least four
- **Scope:** Improved certified lower and upper records across 61 distinct finite dimensions $d \ge 5$ (68 new world-record bounds total).

## Discovery & Certification Timeline (2026-12-18)

1. **Literature Survey (All 10 Primary Sources Downloaded & Inspected):**
   - Inspected `hexagon:2612.03114v1` (Bene–Vértesi, Dec 16, 2026), `hexagon:2612.01243v2` (Marseille Team Maths, Dec 11, 2026), `hexagon:2612.01714v3` (Singh 2026), `arXiv:2610.10477v2` (Heilman–Jones–Malavolta, Nov 14, 2026), `arXiv:2609.35399v1` (Bene–Vértesi, Sep 28, 2026), `arXiv:0901.2009v1` (Briët–Buhrman–Toner), `arXiv:2610.24417v1` (Peng, Oct 17, 2026), `arXiv:2611.22893v1` (Márton–Bene–Diviánszky–Vértesi, Nov 17, 2026), `arXiv:2409.03739v4` (Designolle–Vértesi–Pokutta, PRA 113, 2026), and MPI-MIS Preprint 104/2014 (Hua et al.).
   - Verified that as of Dec 18, 2026, no bound had improved Krivine's 1979 finite-$d$ upper bound for any finite $5 \le d \le 475$, and Bene–Vértesi's qualitative Corollary 2 (`K_G(d) > C_d`) gave no explicit quantitative gain.

2. **Theorem 1 (57 New Certified Lower Bounds, $5 \le d \le 61$):**
   - Derived the exact above-threshold cubic deficit decomposition for $c = c^*(d)/(1-\tau)$ ($\tau > 0$).
   - Proved symbolically in exact `SymPy` integer arithmetic (9 Bernstein–Möbius pieces covering $\{0 \le y \le x \le 1\}$) the strengthened two-meridian inequality $\varepsilon(n) = \frac{3}{10} + \frac{7}{10n}$ for all $n = d - 1 \ge 4$.
   - Constructed and certified four new dimension-free Gaussian integral inequalities (`A1`, `A2`, `B`, `C`, 168 pairwise-disjoint exact rational rectangles) in 30-digit `mpmath.iv`, certifying new lower-bound records on all 57 consecutive dimensions $5 \le d \le 61$ (including $K_G(5) \ge 1.550061400 > 1.55$ and shifting the cubic-vs-Gaussian crossover from $d=45/46$ to $d=61/62$).

3. **Theorem 2 (First Strict Improvements over Krivine 1979 for $d = 5, 6, 7$):**
   - Proved the universal second-variation zonal spectral bound for all $d \ge 3$, built multi-symmetry zero-aliasing piecewise-constant sign families (`s4_sym` $q \in \{3, 5, 7\}$, octahedral `x123`, `zonal1d`) with exact closed-form trigonometric antiderivatives (zero quadrature truncation error), exact dimensional lifting $T^{(k \to d)}$, and an exact zero-infinite-tail ring $\times$ squared-Gegenbauer filter ($L_{\text{poly}} = 220$, 200-digit `mpmath.iv`).
   - Certified $K_G(5) \le 1.57580140$ (`-0.03030669` vs Krivine, closing 56.3% of the open gap), $K_G(6) \le 1.61627460$ (`-0.01476098`, 35.2% gap shrunk), and $K_G(7) \le 1.64680699$ (`-0.00283870`, 12.7% gap shrunk).

4. **Theorem 3 (First Strict Improvements over Krivine 1979 in High Dimensions, $d \in \{26, 30, 40, 50, 64, 100, 150, 200\}$):**
   - Generalized five-variable Fourier rounding to finite-$d$ uniform spherical auxiliaries with an elementary 3-line Banach–Parseval tail bound (Schur product submultiplicativity), 64-box `mpmath.iv` Trefethen–Weideman strip bounds, sub-Gaussian Chernoff Poisson bounds, and Rump/Higham outward midpoint-radius arithmetic, beating Krivine (1979) on all 8 tested dimensions (up to `-0.00122076` at $d=64$).

5. **Independent Coordinator Audit & Replay:**
   - Verified all 10 primary sources against downloaded PDFs/text and arXiv API metadata (fixing the $d=3$ reference to `hexagon:2612.01714v3` Eq. (1.16) and author order on `arXiv:2611.22893v1`).
   - Re-ran the staged `verify_all.py` independently from scratch with exit code 0, verified `SHA256SUMS` on all tracked files, and passed strict zero-leak audit with 0 hits.
