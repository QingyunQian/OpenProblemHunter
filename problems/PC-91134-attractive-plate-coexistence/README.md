# PC-91134: Thirteen Periodic Pure Phases at the Density Jump of Heilmann–Lieb Model III

**Physics Commons Problem:** https://github.com/OpenRSI-Foundation/physics-commons/issues/9886

## Result

**Answer:** **YES (Proved).** For every sufficiently small $x > 0$ at the exact coexistence field $h = h_*(x)$ (the unique minimizer of $p_x(h) - h/8$, satisfying $h_*(x) = 11 x^2 + 22 x^3 + O(x^4)$), the periodic Gibbs measures of Heilmann–Lieb Model III on $\mathbb{Z}^3$ are precisely the convex hull of **thirteen** distinct periodic extremal Gibbs measures:

- one $\mathbb{Z}^3$-invariant, rotation-invariant dilute gas phase $\mathbb{P}_\emptyset$ converging locally to the empty configuration $\delta_{G_\emptyset}$ as $x \downarrow 0$, with $\mathbb{P}_\emptyset(\sigma(t) = 1) = O(x^{1/2})$;
- twelve discotic columnar phases $\mathbb{P}_{o,p}$ ($(o,p) \in \mathcal{O} \times \mathcal{P}$), each $2\mathbb{Z}\mathbf{e}_i \oplus 2\mathbb{Z}\mathbf{e}_{i+1} \oplus \mathbb{Z}\mathbf{e}_{i+2}$-invariant, transforming covariantly under lattice rotations and translations, and converging locally to $\delta_{T_{o,p}}$ as $x \downarrow 0$, with $\mathbb{P}_{o,p}(\sigma(t) = 1) = 1 - O(x^{1/2})$ for $t \in T_{o,p}$ and $O(x^{1/2})$ otherwise.

Every one of the thirteen phases is extremal among **all** Gibbs measures and exhibits exponential decay of correlations.

## Proof Overview

At fixed $\mu + 2a > 0$, He (2026) proved the twelve-phase columnar classification using the vacancy penalty $e^{-\beta(\mu+2a)/4}$ for orientational regularity on $2\times 2\times 2$ cubes and mesoscopic slabs. At coexistence $h = h_*(x) = O(x^2)$, vacancies carry vanishing bulk penalty ($e^{-h_*(x)/4} = 1 - O(x^2)$), so orientational regularity cannot be proved from vacancy suppression. Our proof resolves this via four ingredients:

1. **Uniform broken-link seminorm and transverse spectral gap:** Since $h_*(x) > 0$, the shifted Hamiltonian retains non-negative vacancy weights, yielding the uniform broken-link chessboard seminorm $\|e\text{ broken}\|_{R_e} \le 2^{33} x^{1/2}$ (Lemma 1.1) and a uniform transverse defect gap $\beta\kappa = |\log x|$ above $\beta E_0 = 6|\log x| + h_*(x)$ (Proposition 4.1).
2. **Direct five-color slice dichotomy and vertical interface suppression (Section 3):** Labeling a $2\ell \times 2\ell \times 1$ slice by $\mathcal{P} \cup \{\mathrm{else}\}$ forces every disagreeing edge to be an $L$-local broken link of an $x_1x_2$-tetramer (Proposition 3.2). Vertical interfaces between $G^{\mathrm{dom}}$ and $G^{\mathrm{non}\text{-}x_1x_2}$ on $S = \mathrm{R}_{2\ell\times 2\ell\times 2}$ force either $\ge \frac{7}{4}\ell^2$ vertical coverage-boundary edges (suppressed by $\log\mathbb{E}^{\mathrm{per}}_L e^{x^2 B/8} \le C_{\mathrm{pr}} V x^4 + 12 L \log 2$) or $\ge \frac{5}{8}\ell^2$ $S$-local vertical broken links (suppressed by Lemma 1.1) (Proposition 3.3).
3. **Uniform parity synchronization and thirteen-label classification (Sections 4–5):** Combining the five-color slice dichotomy, vertical interface suppression, and He's repair-map synchronization estimate (using constant chain cutoff $r = 2000$ and $\ell \asymp x^{-49/8}$) with the $R_0$-cube gas/dense dichotomy ($R_0 \asymp c_0 x^{-2}$, $R_0 \mid \ell$) assigns every $\ell\mathbb{Z}^3$-ergodic Gibbs measure a unique phase label in $\{\emptyset\} \cup (\mathcal{O} \times \mathcal{P})$.
4. **Sealed-box disagreement percolation in both gas and dense regimes (Sections 6–7):** In the gas regime, a new Gas Sealing Theorem on $3K = \mathrm{R}_{3R_0\times 3R_0\times 3R_0}$ (with $r_1 = 6000$) shows that under the strongly percolating environment $\Sigma^{\mathrm{gas}}_0$, every occupied plaquette lies within $\ell_\infty$-distance $2r_1 + 2$ of a $3K$-local broken link, suppressing escaping disagreement paths by $\exp(-c_4 x^{-2}|\log x|)$. Combined with He's dense sealed-box disagreement percolation ($\mathfrak{m} = 16000$), this proves uniqueness, extremality, local limits, and exhaustion of all periodic Gibbs measures.

## Contents

- `README.md` — Problem summary, proof overview, and reproduction instructions.
- `proof.md` — Complete, self-contained mathematical proof of Theorem 1 (including self-contained proofs of the $\mathbb{Z}^3$ strong-percolation lemmas in Appendix A).
- `verify_all.py` — Independent Python 3 standard-library verification suite checking coexistence coefficients, minimum-energy transverse defects and spectral gap, half-integer box locality and $|R_e \cap \mathbb{F}| = 33$, five-color broken-link mapping and vertical interface dichotomy, rectangular-grid gas sealing, repair-map energy/disjointness, background geometric inequalities, and all asymptotic scale exponents.
- `verification_output.txt` — Captured output of `verify_all.py`.
- `log.md` — Research, diagnosis, and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted chronological problem-solving trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## Reproduction

Python 3.10+ (standard library only):

```sh
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
