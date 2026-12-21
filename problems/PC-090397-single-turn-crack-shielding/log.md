# Correction to the original work log

The historical log below contains superseded claims. See proof.md for the corrected theorem. After reproducing the lower-wall discrepancy we abandoned the clipped grid, inserted exact kinks, graded the transverse mesh and refined the original boxes. Direct trial testing on the old partition was insufficient. We replaced both small-deficit regimes with a restricted tube estimate using the weak equation. The full problem remains open in this work.

# Research Log — PC-90397 (Global Optimality of the Single-Turn Crack History)

## 1. Review of Prior Submissions and Open Gap
- Reviewed Physics Commons `#3419` (proposal by Zhang & Cui), `#3573` (Yu & Qian: midpoint localization $|p(2)| > 17/24$), `#3654` (Titov: Schwarz–Christoffel map of $\Omega_P$, $0.0908092928 < D(P) < 0.0908092930$, existential local optimality), `#3674` (Zhang & Cui: leading $d^{4/3}$ loss law), `#3680` (Titov: finite central-window exclusion for changes confined to $|x - 2| \le \frac{3}{5} d^{1/3}$), and `#3716` (Zhang & Cui: full two-peak family).
- Identified the two remaining barriers blocking a complete global proof over all admissible real Lipschitz histories $p \in \mathcal{A}$:
  1. Extending the local/central-window optimality argument down to arbitrary non-localized Lipschitz perturbations across ALL scales $0 < d \le d_*$ with explicit, non-existential constants (removing the central-window confinement hypothesis of `#3680`).
  2. Certifying all macroscopic and intermediate deficits $d \in [d_*, 1]$ across the infinite-dimensional space of Lipschitz paths without finite-element discretization error or quadrature error.

## 2. Breakthrough 1 — Exact Sandwich-Domain Monotonicity Branch-and-Bound (Part A)
- Observed that for any $p \in \mathcal{A}$ with $p(2) = 1 - d \ge 0$, the deficit $h := P - p$ is weakly increasing on $[1, 2]$, weakly decreasing on $[2, 3]$, and $2$-Lipschitz ($|h'| \le 2$ a.e.).
- Partitioning the 5D monotone $2$-Lipschitz checkpoint polytope $(h(x_1), h(x_2), h(x_3), d, h(y_1))$ at exact dyadic grid nodes $x_1 = 42/32, x_2 = 52/32, x_3 = 59/32, y_1 = 74/32$ produces, for each box $B$, exact piecewise-linear envelopes $\underline{h}_B^{\mathrm{safe}} \le h \le \overline{h}_B^{\mathrm{safe}}$ (after exact rational kink-sag adjustment) such that a single sandwich domain $\Omega^{\mathrm{sand}}(B) \subseteq \Omega_p$ sits inside EVERY admissible $\Omega_p$ in box $B$.
- By Dirichlet domain monotonicity, any $Q_1$ trial function $u_B$ on $\Omega^{\mathrm{sand}}(B)$ yields a rigorous upper bound $D(p) \le \mathcal{E}(u_B)$.
- Eliminated ALL quadrature, Fourier-truncation, and solver-accuracy errors by evaluating $\mathcal{E}(u_B)$ via exact closed-form polynomial cell integrals, a pointwise degree-4 Taylor + geometric remainder bound on $1/J(\xi)$, exact continuous Fourier sine coefficients of piecewise-linear traces at $x = 1$, and an exact Parseval $H^1$ DtN tail bound for $k > 4 n_y$.
- Multi-resolution exact-`Fraction` branch-and-bound certified **100% of $d \in [\frac{1}{64}, 1]$** in just **238 total leaves** (`19.8 KB` tree):
  - Slice 1 ($d \in [\frac{3}{64}, 1]$, `64x64`): 220 leaves, max exact upper `0.09069969` (margin `+0.00010956`),
  - Slice 2 ($d \in [\frac{1}{64}, \frac{3}{64}]$, `128x128`): 18 leaves, max exact upper `0.09076482` (margin `+0.00004443`),
  with independent 25-digit `mpmath.iv` interval cross-checks on the worst-margin leaf of both slices matching to `-1.000e-08` (exactly the added float64 rounding cushion).

## 3. Breakthrough 2 — Pure-`mpmath.iv` Krawczyk Certification of the SC Map (Stage 0)
- Re-derived the 7-vertex Schwarz–Christoffel map of $\Omega_P$ and proved the exact closed-form conformal renormalized energy identity
  $$D(P) = \frac{2}{\pi}\log\!\left(\frac{c_0^{(P)} c_\infty^{(P)}}{16}\right) - \sum_{k=0}^\infty \frac{8}{\pi(2k+1)}\!\left(\coth\!\frac{3(2k+1)}{2} - 1\right).$$
- Proved a 4-line self-contained Bernstein-ellipse Cauchy remainder bound for self-certified 44-point Gauss–Legendre quadrature (verifying exactness on Chebyshev $T_0 \dots T_{87}$ to $2.17 \times 10^{-20}$ in 50-digit `mpmath.iv`).
- Certified the 5D log-gap root via Krawczyk's theorem ($K(B) \subset \operatorname{int}(B)$, $\|I - Y J(B)\|_\infty \le 3.65 \times 10^{-6}$), yielding $D(P) \in [0.090809251280046, 0.090809334506743]$ and exact corner modes $a_1, a_2, b_1, c_1$ with zero `python-flint` dependency.
- Discovered the exact closed-form boundary flux identity $\int_a^b g_L(x)\,dx = \frac{1}{\sqrt{2}\pi}\log(t_b/t_a)$, showing that the Hadamard shape-derivative integral on the lower lip exceeds the upper lip by $4.5\times$ on $[1, 2]$ and $8.7\times$ on $[2, 3]$.

## 4. Breakthrough 3 — Potential-Theory Subadditivity, Conformal Upper Strips, and Outward-Doubling Dyadic Proof (Part B1 & B2)
- Rejected naive linear shear of $u_P$ (which suffers $O(d)$ blowup from $(h')^2$ and the re-entrant $5\pi/4$ corner at $(1, 2\pi)$) and naive fixed-depth upper collars (which suffered an artificial $O(h)$ ramp penalty).
- Established the **Potential-Theory Subadditivity Lemma**: taking $w_{\mathrm{upper}} := \max_i w_i$ over overlapping $w_i \in H^1_0(\Omega_P)$ with $0 \le w_i \le u_P$ gives $\int_{\Omega_P} \nabla u_P \cdot \nabla w_{\mathrm{upper}} = 0$ and $\int |\nabla w_{\mathrm{upper}}|^2 \le \sum_i \int |\nabla w_i|^2$ with zero glueing error.
- Exploited conformal monotonicity of $U(t, \tau) = \frac{1}{\pi}\arctan(\tau/t)$ in $\tau > 0$ on $\mathbb{H}$ to construct single continuous PWL-height conformal upper strips $W(t, \tau)$ achieving $\sim 1.15\times$ of the exact Hadamard integral, with exact cancelled-$H$ derivative bounds and $\chi^2/3$ endpoint ramps.
- Paired subadditive upper cutoffs against pairwise disjoint sheared PWL lower bumps using Abel summation by parts on monotone $h$:
  - **Part B1 ($d \in (\frac{1}{512}, \frac{1}{64}]$, $w = 0.40 d^{1/3}$):** Fixed outer bumps + apex/mid-zone budget, all certified in `mpmath.iv` with margins `1.67x` (Apex+Mid), `1.27x` & `1.04x` (Left), `1.31x` (Right).
  - **Part B2 ($d \in (0, \frac{1}{512}]$, $w = 0.25 d^{1/3}$):** Outward-doubling dyadic sequence $w_k = 2^k w(d)$ stopping at $w_K \in [\frac{1}{16}, \frac{1}{8})$ eliminates any gap strip completely. All infinitely many dyadic shells pass with worst margins `4.69x` (Left) and `2.62x` (Right) growing as $s^{-8/3} \to \infty$; Apex margin is `124.3x`; Left outer margins are `6.70x / 2.24x / 1.59x`; 6-slice uniform Right outer margins are `28.86x / 1.28x`.

## 5. Final End-to-End Verification
- Ran `python3 -B -u verify_all.py`: all four stages, 25-digit `mpmath.iv` worst-leaf cross-checks, all three negative controls, and all `#3419` / `#3674` benchmark checks passed in `44.89 s` with exit code `0`.
