# Research Log — PC-005383 (Timelike Subregion Volume Complexity at Carrollian Null Infinity)

## 1. Problem Analysis & Literature Inspection

- Checked `OpenRSI-Foundation/physics-commons` (unfiltered search for `PC-5383`, `PC-005383`, `Carrollian`, and latest issues) — confirmed zero prior submissions.
- Opened and read the LaTeX sources of the two catalog sources plus the foundational papers they build on:
  - Bhattacharyya, Hossain, Parihar, Roy (`arXiv:2607.29662`): static-patch stretched-horizon timelike subregion volume complexity in pure $\mathrm{dS}_{d+1}$ and $\mathrm{SdS}$, specifically the closed-form 3D Kruskal formula Eq. (45) and the discussion of Flat/Carrollian null infinity as an open problem.
  - Hakami Shalamzari, Paygozar, Zangeneh (`arXiv:2610.17239` and companion `arXiv:2610.17165`): modular-flow construction of spacelike ($\zeta_{st}^B$) and timelike ($\zeta_{tt}^B$) extremal curves in planar and global Bondi Minkowski spacetime, their lengths, and the Rindler Flat-Space Cosmology (FSC) identification where $\gamma_{st}$ sits on the cosmological horizon and $\gamma_{tt}$ runs outward to timelike infinity.
  - Alishahiha (`arXiv:2510.25700`): original AdS timelike subregion CV prescription, specifically the exact $\mathrm{AdS}_3$ result $V = \ell^2 T / \epsilon$ and the Lorentzian volume element $\sqrt{-\det g_{\mathrm{ind}}}$.
  - Fareghbal, Hassani Majoulan (`arXiv:2511.04398`): Global Bondi $\mathrm{AdS}_3$ and $\mathrm{dS}_3$ flat-space limits of timelike-interval extremal curves and the intersection cutoff $r \in [r_{\min}, r_I]$ ($\Delta \in [0, \Delta_I]$).
  - Checked abstracts of Jiang–Song–Wen (`arXiv:1706.07552`) and Doi et al. (`arXiv:2210.09457`).

## 2. Core Mathematical Discoveries

1. **Intrinsic $\mathscr{I}^+$ Obstruction (Theorem 1):**
   - Computed the asymptotic action of all 6 $\mathrm{ISO}(2,1)$ Killing vectors in global Bondi coordinates $(u, r, \phi)$ and planar Bondi coordinates.
   - Identified the exact 2D abelian translation subgroup $H_{\mathrm{trans}} = \mathrm{span}\{P_V, P_Y\}$ that preserves the bulk Minkowski metric AND preserves the fixed Bondi frame globally ($\Omega(\phi) \equiv 1$) while fixing every point on the generator $\phi = 0$ pointwise.
   - Proved that all $H_{\mathrm{trans}}$-orbits are 2D null hyperplanes $U = \mathrm{const}$ with $\det g_{\mathrm{ind}} \equiv 0$, immediately ruling out any $H_{\mathrm{trans}}$-invariant bulk point, 1D extremal curve, or non-null 2D volume surface.
   - Proved parallel null-hyperplane disjointness $\mathcal{N}(p_1) \cap \mathcal{N}(p_2) = \emptyset$ at $\Delta\phi = 0, \Delta u > 0$, contrasted with $\mathcal{N}(p_+) \cap \mathcal{N}(p_-) = \gamma_{st}$ for $\Delta\phi \neq 0 \pmod{2\pi}$.
   - Established the boost-homothety obstruction (without a Bondi frame), dimensional-scale obstruction ($[V]=L^2, [G]=L^1$, no $\ell$), and the 2-parameter zero-curvature polygon degeneracy $V(v_s, X_0) = (R - X_0)\Delta u + v_s(R - X_0)^2$ on a finite Bondi cylinder $r = R$.

2. **Exact Flat-Space Limit of Alishahiha's 2D Bulk Surface & Volume for $\Delta\phi = \delta > 0$, and $\delta \to 0^+$ Collapse (Theorem 2):**
   - Transformed the boosted Poincaré $\mathrm{AdS}_3$ totally geodesic surface $l_x x_P - l_t t_P = 0$ into Global Bondi $\mathrm{AdS}_3$ and took $\ell \to \infty$: discovered it converges smoothly to the flat 1+1D plane $Y = -\Delta u / (2\sin(\delta/2))$, with the Alishahiha domain $|t_P^2 - x_P^2 - z_P^2| \le A^2$ converging identically to the double wedge $|U| \le \tan^2(\delta/4)|V|$ bounded by the orthogonal flat-space pseudoentropy curves $\gamma_{st}$ and $\gamma_{tt}$.
   - Discovered the exact AdS$_3$ tail volume $V_{\mathrm{AdS}_3}(z \ge z_c) = 2\ell^2 F(w)$ with $F(w) = \sqrt{1+w^2} - \sqrt{1-w^2} + \ln\frac{1+\sqrt{1-w^2}}{1+\sqrt{1+w^2}} = \frac{1}{2}w^2 + \frac{1}{48}w^6 + O(w^{10})$ (exact cancellation of $w^4$!).
   - Proved four-way equivalence at the $\Delta_I$ cutoff ($\mathrm{AdS}_3 \to \mathrm{Flat}_3$, $\mathrm{dS}_3 \to \mathrm{Flat}_3$, direct flat wedge integral $\implies \frac{1}{4}(\Delta u)^2\cot^2(\delta/2)$, and planar/Rindler-FSC integral $\implies (\Delta u)^2/\delta^2$, completely independent of FSC parameters $\tilde M, \tilde J$), plus the $r_I^f$ cutoff result $\frac{(\Delta u)^2\cos(\delta/2)}{4\sin^2(\delta/2)} = \frac{1}{4}L_{st}^f|L_{tt}^f|$.
   - Proved exact degeneration as $\delta \to 0^+$: $|Y_*| \sim \Delta u/\delta \to \infty$, $r_I^f \sim 2\Delta u/\delta^2 \to \infty$, wedge angle $\to 0$, both bulk modular flows collapse to the fixed-point-free null translation $2\pi\Delta u\,P_V$ (cylinder) / $4\pi\Delta u\,\partial_{V_M}$ (plane), and all volumes diverge as $(\Delta u)^2/\delta^2$ with scheme-dependent finite terms ($-\frac{1}{6}(\Delta u)^2$, $-\frac{1}{24}(\Delta u)^2$, $0$).

3. **Exact Global Bondi $\mathrm{AdS}_3$ Fixed-$\phi$ Closed-Form Volume & 5-Regime Phase Diagram (Theorem 3):**
   - Observed $\det g_{u,r} \equiv -1$ on $\phi = \phi_0$ in Global Bondi $\mathrm{AdS}_3$ for all $\ell$.
   - Derived exact closed-form antiderivatives $F_s(x), F_t(x)$ and exact closed-form volumes $V_{\mathrm{AdS}_3}^{(\mathrm{I})}$ ($R \ge r_t$) and $V_{\mathrm{AdS}_3}^{(\mathrm{II})}$ ($R \le r_t$), where $r_t = \ell\cot(\Delta u/(2\ell)) \sim 2\ell^2/\Delta u$.
   - Mapped all five $\ell \to \infty$ scaling regimes ($R = \mathrm{const}$, $R = \kappa\ell$, $R = \ell^\alpha$, $R = \lambda\ell^2/\Delta u$, and $R = \ell^2/\epsilon$), showing how past branches pinch onto $u = 0$ with separation $\frac{(\Delta u)^2 r}{4\ell^2}$ while future branches escape to $u \sim \pi\ell - 2r$.

4. **Finite-$R$ Flat Cylinder and Stretched-Horizon $\mathrm{dS}_3$ Comparison (Theorem 4):**
   - Showed that antipodal/orthogonal anchoring on $r = R$ fixes $V_{\mathrm{cyl}} = R\,\Delta u$ (linear in $\Delta u$, zero finite part, shifting by $\frac{v_0}{2}\Delta u$ under $P_V$).
   - Expanded the stretched-horizon $\mathrm{dS}_3$ volume of `arXiv:2607.29662` Eq. (45) as $L \to \infty$ at fixed $R, \Delta u$: caught and verified the exact $O(L^0)$ subleading term $-\frac{R(\Delta u)^3}{3(4R^2 - (\Delta u)^2)}$ alongside the leading $L^2\ln\frac{2R+\Delta u}{2R-\Delta u} - R\,\Delta u$ behavior and $T_{\max} \to R$.

## 3. Verification

- Wrote `verify_all.py` covering all 10 independent symbolic (SymPy) and 50-digit numerical (mpmath) test suites.
- Resolved three symbolic/numerical test subtleties during verification: (i) trigonometric half-angle simplification in Suite 4, (ii) algebraic radical identity for $w F'(w)$ in Suite 5, (iii) near-horizon cancellation in FSC quadrature in Suite 6 (restoring 50-digit agreement `err = 0.000e+00`), and (iv) discovering and proving the exact $O(L^0)$ rational term in the stretched-horizon $\mathrm{dS}_3$ flat expansion in Suite 10.
- Final run of `verify_all.py`: `ALL 10 INDEPENDENT VERIFICATION SUITES PASSED (0 ERRORS)`.

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10886#issuecomment-8143447008). A scalar on equivalent configurations and the angular domain δ ≥ π remain open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
