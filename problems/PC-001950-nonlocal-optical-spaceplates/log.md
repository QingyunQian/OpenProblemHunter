# Investigation & Verification Log — PC-001950

## Summary of Research Progression

1. **Literature Verification:** Downloaded and directly opened all 11 references from arXiv (`2503.00519`, `2605.08880`, `2201.11340`, `2209.03552`, `2003.06918`, `2002.06791`, `2012.08613`, `1405.0238`, `0710.3575`, `1805.02140`, `2112.10816`), verifying exact benchmarks (Kalyan–Chaudhary–Shitrit 2026 SUS/CCSS/High-C, Chen–Monticone 2021, Reshef et al. 2021, Guo–Wang–Fan 2020) and exact prior limitations (Shastri–Monticone Eq. (3) 1D TE-only bound and Miller's overlapping-nonlocality conjectures).
2. **Exact Causality, Monochromatic Spectral-Shift, and Broadband Maxwell–Pythagoras Bounds (Theorems 1–3):**
   - Proved zero-smearing forward light-cone causality of unit-cell-averaged 0th-order transmission, eliminated arbitrary common phase $\phi_0(\omega)$ via the Chebyshev semicircle kernel, and proved the quasistatic polarizability sum rule (Theorem 1(c), with closed-form Eqs. (2.8)–(2.9) scoped explicitly to minimum-phase slabs such as 1D multilayers).
   - Proved the $4\times 4$ unitary block-determinant identity eliminating reflection phases, fixed-angle interference cancellation, and $L$-averaged finite-box spectral-shift monotonicity (Lemma 3.4 via Fejér eigenphase averaging and Hellmann–Feynman derivative bounds across open channels, evanescent orders, and BICs) yielding the monochromatic bound (Theorem 2 & Corollaries 2.1–2.3).
   - Derived exact Bloch-Floquet Wigner–Smith and lateral-shift identities and the Maxwell–Pythagoras lower bound, complementary to Shastri–Monticone Eq. (3) (removing the $R\cdot\mathrm{NA}\le 1$ divergence and extending to TM and 2D/3D subwavelength metasurfaces, while noting Shastri–Monticone Eq. (3) is tighter at moderate/low index and moderate $R\cdot\mathrm{NA} > 1$) (Theorem 3).
3. **Complex-Frequency Contrast, Period-Independent Berezin–Li–Yau Bounds, & Scope Notes (Theorems 4–5):**
   - Established the complex-frequency volume-operator contrast bound valid for arbitrary loss, dispersion, and period $\Lambda$ (Theorem 4).
   - Proved the period-independent Berezin–Li–Yau & Lippmann–Schwinger bound valid for lossless superwavelength/aperiodic structures ($\Lambda \to \infty$) and arbitrary diffraction orders $\epsilon_{\mathrm{diff}}$, noting its trivial `bw_max = 2.0000` ceiling in Suite 5.2's ultrathin benchmark and that tightness/achievability remain open (Theorem 5).

## Independent Audit & Replay

- Audited all 11 references and exact locators against the opened papers: normalized first author order on `arXiv:2503.00519` (`F. Monticone, N. A. Mortensen, et al.`), removed secondary mention of un-opened `Glasgow et al. 2001`, and aligned `arXiv:1405.0238` equation locators to `Secs. II.D & III, Eqs. (16)–(20), (22)–(27)`.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py`: all 5 verification suites passed cleanly in 16.34 s with **0 violations** across symbolic/40-digit `mpmath` checks, 100 TMM stacks, 45 full-wave 3D conical RCWA metasurfaces, exact 2D finite-box Maxwell diagonalizations, coupled Fabry–Pérot & GMR realizations, and all 7 published benchmarks.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.
