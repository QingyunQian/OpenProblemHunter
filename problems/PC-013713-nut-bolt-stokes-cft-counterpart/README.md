# PC-013713: Dual CFT Counterpart of the NUT/Bolt Stokes Phenomena in the Biaxial No-Boundary Wave Function

- **Problem ID:** `PC-13713` (`PC-013713`)
- **Field:** Gravitation / Quantum Cosmology / Holography
- **Result:** Complete negative resolution with exact structural characterization across both Setting (i) (holographic no-boundary proposal $\Psi_{\mathrm{hol}} = e^{i S_{\mathrm{ct}}}/Z_{\mathrm{CFT}}[S^3_\alpha]$) and Setting (ii) ($\Lambda < 0$ Euclidean $\mathrm{AdS}_4$ / dual 3D CFT partition function $Z_{\mathrm{CFT}}[S^3_\alpha]$).

## Main Theorems

1. **Universal Renormalized Functional & Bolt-Radius Sign Flip (Theorem 1):** Both $\mathrm{dS}_4$ ($\Lambda > 0$) and Euclidean $\mathrm{AdS}_4$ ($\Lambda < 0$) biaxial Bianchi IX NUT/Bolt actions are controlled at $V \to \infty$ by the identical dimensionless functionals $\mathcal{F}_{\mathrm{NUT}}(\alpha) = \frac{1+2\alpha}{(1+\alpha)^2}$ and $\mathcal{F}_{\mathrm{Bolt},\pm}(\alpha) = \frac{1}{27}(17 - \alpha \mp \frac{\Delta(\alpha)^{3/2}}{(1+\alpha)^2})$ with $\Delta(\alpha) = \alpha^2 - 10\alpha - 2$, while the bolt $S^2$ radius-squared flips sign identically: $p_{0,\pm}^{\mathrm{dS}}(\alpha) = -p_{0,\pm}^{\mathrm{AdS}}(\alpha) = \frac{2}{9}(5 - \alpha \mp \sqrt{\Delta(\alpha)})$.
2. **Exact Complex $A_2$-Fold Mechanism & Large-$V$ Convergence (Theorem 2):** Proven symbolically in $\mathbb{Q}(\sqrt{3})$, Lehners' two bulk Bolt Stokes points arise from complex $A_2$ fold points at $\alpha_{\mathrm{fold},\pm}^{\mathrm{dS}}(\tilde{V}) = \alpha_\pm(1 + 4/\tilde{p}_1) - i\frac{4(1+\alpha_\pm)^2}{27}\tilde{V}^{-1} + \mathcal{O}(\tilde{V}^{-4/3})$ and converge as $V \to \infty$ to $\alpha_- = 5 - 3\sqrt{3}$ and $\alpha_+ = 5 + 3\sqrt{3}$ (both eliminating the same sheet $\mathcal{F}_{\mathrm{Bolt},-}$), while the two dominance switches converge to $\alpha_{D1}(\infty) = 2$ and $\alpha_{D2}(\infty) = \alpha_{\mathrm{HP}} = 6 + 2\sqrt{10}$.
3. **Setting (ii) ($\Lambda < 0$ / $Z_{\mathrm{CFT}}[S^3_\alpha]$, Theorem 3):** Only $\alpha_+ = 5 + 3\sqrt{3}$ survives algebraically—as the real Euclidean $\mathrm{AdS}_4$ Bolt-nucleation $A_2$ fold point strictly hidden inside the NUT phase ($\alpha_+ < \alpha_{\mathrm{HP}}$). At $\alpha \le \alpha_-$, real AdS Bolts have $p_0^{\mathrm{AdS}} < 0$ (naked interior singularity), while complex Bolts on $(\alpha_-, \alpha_+)$ have zero Picard–Lefschetz intersection with $\mathbb{R}_+$. Thus $Z_{\mathrm{CFT}}[S^3_\alpha]$ has two phases (NUT $\to$ permanent Bolt$_+$ at $\alpha_{\mathrm{HP}}$) rather than three.
4. **Setting (i) (Holographic No-Boundary Proposal, Theorem 4):** By the Reciprocal Dominance-Inversion Theorem, $\frac{1}{\mathcal{C}}\log|\Psi_{\mathrm{hol}}| = \min_{\mathcal{S}_{\mathrm{CFT}}}\Re\mathcal{F}_s \le \max_{\mathcal{S}_{\mathrm{bulk}}}\Re\mathcal{F}_s = \frac{1}{\mathcal{C}}\log|\Psi_{\mathrm{bulk}}|$, so $\Psi_{\mathrm{hol}} = e^{i S_{\mathrm{ct}}}/Z_{\mathrm{CFT}}$ misses the $(2, \alpha_{\mathrm{HP}})$ Bolt window entirely and reverses the transition direction at $\alpha_{\mathrm{HP}} = 6 + 2\sqrt{10}$ (NUT $\to$ Bolt$_+$ instead of Bolt$_+$ $\to$ NUT).

## Contents

- `proof.md` — Complete self-contained mathematical proof and phase-diagram comparison.
- `verify_all.py` — Reproducible Python verification suite (NumPy/SciPy only) testing all 6 independent checks.
- `verification_output.txt` — Exact captured stdout from running `verify_all.py`.
- `log.md` — Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Sanitized research trajectory.
- `SHA256SUMS` — Integrity checksums for all tracked files.

## Reproducing Verification

```bash
python3 verify_all.py
```
