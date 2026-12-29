# PC-003378: Subtracting Crossed-Channel Contour Contributions in the AdS Partial-Wave Limit

- **Physics Commons ID:** `PC-003378` (`PC-3378`)
- **Field:** High-energy theory / QFT in AdS / Conformal Bootstrap (`high-energy`)
- **Primary Source:** B. C. van Rees & X. Zhao, *Flat-space Partial Waves From Conformal OPE Densities*, https://arxiv.org/abs/2312.02273
- **Result:** **Resolved affirmatively** for all boundary dimensions $d \ge 2$ (even and odd), accompanied by a sharp structural no-go theorem proving why naive shadow-symmetric (e.g., Polyakov–Regge) subtractions fail.

## Main Result

1. **Shadow-Symmetry Obstruction (Theorem 1):** Any real-analytic subtraction preserving $\Delta \leftrightarrow d - \Delta$ shadow symmetry forces $\lim_{R\to\infty} c^{\mathrm{sub}}(\frac{d}{2}+iRy, \ell)/c_c(\frac{d}{2}+iRy, 0)$ to be strictly real on the negative real axis $s = -y^2 < 0$, contradicting $\operatorname{Disc}_s f_\ell(-y^2) \neq 0$; moreover, subtracting full crossed-channel Polyakov–Regge blocks removes the physical flat-space partial wave itself.
2. **Exact Finite-$R$ Boundary-Data Subtraction (Theorem 2 — Form I, all $d \ge 2$):** Built strictly from finite-$R$ crossed-channel boundary OPE data $\{(\Delta_\phi, \hat\Delta_k, \hat\ell_k, a_k^2)\}$ with zero flat-space input,
   $$\Delta c_{\mathrm{sub}}^{\mathrm{I}}(\Delta, \ell) = -\sum_k r_{\Delta+1-d, \ell+d-1}^{-1}\,\frac{\sin\!\big(\pi\beta_+ - \alpha_k^{(d)}\big)}{\sin\!\big(\pi\beta_+ + \alpha_k^{(d)}\big)}\,\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, \ell),$$
   where $\beta_+ = \frac{\Delta-\ell-d+2}{2}$, $\alpha_k^{(d)} = \pi(\frac{\hat\tau_k + d - 2}{2} - \Delta_\phi)$, $r_{\Delta+1-d, \ell+d-1}$ is Caron-Huot's exact spurious-pole residue ratio (`arXiv:1703.00278`, eq. (A.11)), and $\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, \ell)$ is the Lorentzian inversion integral of the $k$-th crossed-channel block with the inverted block $G_{\Delta+1-d, \ell+d-1}(z,\bar z)$ replaced by the **direct-channel conformal block** $G_{\ell, \Delta}(z,\bar z)$.
   - Cancels every spurious pole at $\beta_+ = n + \frac12$ identically at finite $R$ in all $d \ge 2$, and cancels the entire wrapped-contour $T_1$ term identically in all even $d$.
   - Breaks $\Delta \leftrightarrow d - \Delta$ shadow symmetry minimally while preserving real-analyticity $F_R^{\mathrm{sub}}(\Delta^*) = \overline{F_R^{\mathrm{sub}}(\Delta)}$.
   - Vanishes exponentially in the safe region ($\Delta_E < 0$) and recovers the exact analytic continuation $n_\ell^{(d)} f_\ell(s)$ on **both sides** ($s_0 \pm i\epsilon$) of every left-hand cut (both heavy $\mu_k \ge 2m$ and light $\mu_k < 2m$, scalar and spinning, and multi-particle two-particle cuts $s \le 0$).
3. **Universal Operator-Independent Monodromy Form (Theorem 3 — Form III):** Replacing $\tan(\pi\beta_+)\frac{\sin(\pi\beta_+-\alpha_k^{(d)})}{\sin(\pi\beta_++\alpha_k^{(d)})}$ by $\tan(\pi\beta_+)\cos(2\alpha_k^{(d)}) - \sin(2\alpha_k^{(d)})$ eliminates all $\alpha_k$-dependent denominators and resums directly into a correlator-level integral against the boundary $\bar z = 1$ monodromy operators $\mathcal{C}_t[\mathcal{G}_{\mathrm{conn}}]$ and $\mathcal{S}_t[\mathcal{G}_{\mathrm{conn}}]$. From the exact quadratic saddle-point equation of the crossing integral, every massive crossed-channel state $\mu_k > 0$ obeys $\Delta_E(s; \mu_k) < \pi|\operatorname{Im}\sqrt{s}|$ throughout the left-hand-cut region off the positive real axis (with positive-LHC threshold slope $2\arccos(\mu_k/\sqrt{4m^2 - s_0}) < \pi$ and negative-LHC large-$y$ asymptotics $\Delta_E(-y^2; \mu_k) = \pi y - 2\mu_k\log y + O(1) < \pi y$), so Form III converges unconditionally on both sides of every left-hand cut (and strictly on the negative-LHC cut lips $s = -y^2 \pm i0$). Combining Form I on the finitely many light bound states ($\hat\tau_k < 2\Delta_\phi$) with Form III on the infinite heavy/multi-particle continuum ($\hat\tau_k \ge 2\Delta_\phi$) covers arbitrary gapped, non-gravitational QFTs on $\mathrm{AdS}_{d+1}$.

## Files in This Directory

- `proof.md`: Complete analytic proof of Theorems 1–3, $d=2, 4$ exact hypergeometric & sheet-2 monodromy proofs, odd-$d$ ($d=3$) derivation, and general gapped-QFT convergence analysis.
- `verify_all.py`: Self-contained independent verification script (9 suites across $d = 2, 3, 4, 5, 6$, including heavy/light/spinning exchanges, 1-loop $\mathrm{AdS}_3$ bubble, and odd-$d$ 4D Minkowski scattering).
- `verification_output.txt`: Full recorded stdout from running `verify_all.py` (`ALL 9 SUITES PASSED`).
- `log.md`: Chronological research and verification log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted AI session trajectory exported directly from the solver transcript.
- `SHA256SUMS`: SHA-256 checksums for all tracked artifacts in this directory.

## How to Reproduce

```bash
python3 verify_all.py
```

Requires Python 3 with `mpmath` and `numpy`.
