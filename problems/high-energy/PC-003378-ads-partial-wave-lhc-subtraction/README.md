# PC-003378: Subtracting Crossed-Channel Contour Contributions in the AdS Partial-Wave Limit

- **Physics Commons ID:** `PC-003378` (`PC-3378`)
- **Field:** High-energy theory / QFT in AdS / Conformal Bootstrap (`high-energy`)
- **Primary Source:** B. C. van Rees & X. Zhao, *Flat-space Partial Waves From Conformal OPE Densities*, https://arxiv.org/abs/2312.02273
- **Result:** **Partial result** — exact proved finite-$R$ $T_1$-cancellation and monodromy subtraction formulas in $d = 2$ and $d = 4$, proved universal spurious-pole cancellation for all $d \ge 2$, a restricted principal-series shadow-symmetry obstruction on $\operatorname{Re}\Delta = d/2$ (with explicit off-cut counterexample $F_R(\Delta) = w\tanh(Rw)$), and conjectured / conditional / numerically supported extensions to odd $d$ ($d = 3$), even $d \ge 6$, non-integer $d$, and general gapped QFTs.

## Main Results (Proved vs. Conjectured / Conditional)

1. **Restricted Principal-Series Shadow-Symmetry Obstruction (Proposition 1 — Strictly on $\operatorname{Re}\Delta = d/2$):** Any real-analytic, shadow-symmetric ratio $F_R(\Delta) = c^{\mathrm{sub}}(\Delta,\ell)/c_c(\Delta,0)$ evaluated **directly on** $\Delta = \frac{d}{2} + iRy$ ($y > 0$) obeys $\overline{F_R} = (1 + O(R^{-3})) F_R$ and therefore cannot converge pointwise *on* $\operatorname{Re}\Delta = d/2$ to a value with nonzero imaginary part. However, there is **no general off-cut no-go theorem**: as shown by the explicit counterexample $F_R(\Delta) = w\tanh(Rw)$ ($w = (\Delta - d/2)/R$, verified in Suite 1g), a real-analytic, shadow-symmetric family can converge to $\sqrt{s}$ when $R \to \infty$ is taken first off the cut before approaching either lip $s \to s_0 \pm i0$. (Separately, subtracting a full crossed-channel Polyakov–Regge block fails because it removes the physical flat-space partial wave $f_{\ell,\mu_k}^{t+u}(s)$ itself.)
2. **Exact Finite-$R$ Boundary-Data Subtraction — Form I (Theorem 2: Proved $T_1$-Cancellation in $d = 2, 4$ & Universal Spurious-Pole Cancellation for All $d \ge 2$):** Built strictly from finite-$R$ crossed-channel boundary OPE data $\{(\Delta_\phi, \hat\Delta_k, \hat\ell_k, a_k^2)\}$ with zero flat-space input,
   $$\Delta c_{\mathrm{sub}}^{\mathrm{I}}(\Delta, \ell) = -\sum_k r_{\Delta+1-d, \ell+d-1}^{-1}\,\frac{\sin\!\big(\pi\beta_+ - \alpha_k^{(d)}\big)}{\sin\!\big(\pi\beta_+ + \alpha_k^{(d)}\big)}\,\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, \ell),$$
   where $\beta_+ = \frac{\Delta-\ell-d+2}{2}$, $\alpha_k^{(d)} = \pi(\frac{\hat\tau_k + d - 2}{2} - \Delta_\phi)$, $r_{\Delta+1-d, \ell+d-1}$ is Caron-Huot's exact spurious-pole residue ratio (`arXiv:1703.00278`, eq. (A.11)), and $\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, \ell)$ replaces the inverted block $G_{\Delta+1-d, \ell+d-1}(z,\bar z)$ in the Lorentzian inversion integral by the direct-channel block $G_{\ell, \Delta}(z,\bar z)$.
   - **Proved:** Cancels every spurious pole at $\beta_+ = n + \frac12$ identically at finite $R$ in **all $d \ge 2$**; cancels the entire wrapped-contour $T_1$ branch identically at finite $R$ in **$d = 2$ and $d = 4$** for arbitrary scalar and spinning crossed-channel primaries $\hat\ell_k \in 2\mathbb{Z}_{\ge 0}$ (and finite sums thereof), preserving real-analyticity.
   - **Conjectured (Conjecture 2.1):** Extension of full wrapped-contour cancellation to **odd $d$** (e.g., $d = 3$), **even $d \ge 6$** (where $(\bar z - z)^{4-2m}$ prevents elementary 1D Dolan–Osborn factorization), and **non-integer $d$**, supported by proved universal spurious-pole cancellation, the all-$d$ identity-block phase match, Caron-Huot eq. (A.13) monodromy, and direct numerical $O(1/R)$ convergence in $d = 3$ (Suite 8).
3. **Operator-Independent Monodromy Form — Form III (Proposition 3) & Conditional General-QFT Convergence:** Replacing $\tan(\pi\beta_+)\frac{\sin(\pi\beta_+-\alpha_k^{(d)})}{\sin(\pi\beta_++\alpha_k^{(d)})}$ by $\tan(\pi\beta_+)\cos(2\alpha_k^{(d)}) - \sin(2\alpha_k^{(d)})$ eliminates all $\alpha_k$-dependent denominators and resums any finite sum into the boundary $\bar z = 1$ monodromy operators $\mathcal{C}_t[\mathcal{G}_{\mathrm{conn}}]$ and $\mathcal{S}_t[\mathcal{G}_{\mathrm{conn}}]$. From the exact quadratic saddle equation $v\sqrt{s} + u\mu = 2m$ ($u^2+v^2=1$), we prove the two limiting inequalities $\partial_{\operatorname{Im}\sqrt{s}}\Delta_E(s_0+i0^+; \mu) = 2\arccos(\mu/\sqrt{4m^2-s_0}) < \pi$ on the positive LHC and $\Delta_E(-y^2; \mu) = \pi y - 2\mu\log y + O(1) < \pi y$ at large $y$. The full convergence claim for general gapped QFTs is explicitly **conditional / numerically supported** on: (A) two-saddle dominance over the large-$R$ contour (assumed, numerically verified in Suites 3–7, 9), (B) $\Delta_E(s;\mu) < \pi|\operatorname{Im}\sqrt{s}|$ away from the two limiting regimes (checked on a finite grid in Suite 9), and (C) interchange of $R \to \infty$ with the infinite crossed-channel operator sum (assumed, tested on a 1-loop $\mathrm{AdS}_3$ bubble in Suite 6).

## Files in This Directory

- `proof.md`: Complete analytic derivations of Proposition 1 (+ counterexample $F_R = w\tanh(Rw)$), Theorem 2 ($d = 2, 4$ & all-$d$ spurious poles), Conjecture 2.1 (odd $d$, even $d \ge 6$, non-integer $d$), Proposition 3 (Form III & limiting saddle slopes), and conditional general-QFT convergence analysis.
- `verify_all.py`: Self-contained independent verification script (9 suites across $d = 2, 3, 4, 5, 6$, including the $F_R = w\tanh(Rw)$ counterexample, heavy/light/spinning $d=2$ exchanges, 1-loop $\mathrm{AdS}_3$ bubble, $d=4$ exchange, and odd-$d$ $d=3$ 4D Minkowski numerical check).
- `verification_output.txt`: Full recorded stdout from running `verify_all.py` (`ALL 9 SUITES PASSED`).
- `log.md`: Chronological research, verification, and revision log.
- `trace/`: Redacted AI session trajectory logs.
- `SHA256SUMS`: SHA-256 checksums for all tracked artifacts in this directory.

## How to Reproduce

```bash
python3 verify_all.py
```

Requires Python 3 with `mpmath` and `numpy`.
