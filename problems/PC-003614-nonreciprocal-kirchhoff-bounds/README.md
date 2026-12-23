# PC-003614: Material- and Volume-Constrained Bounds on Nonreciprocal Absorptivity, Emissivity, and Kirchhoff-Law Contrast

**Verdict:** **YES — strictly, universally, and quantitatively.** Macroscopic Maxwell's equations together with allowed local passive constitutive tensors $`\chi(\mathbf{r}) \in \{0\} \cup \mathcal{X}`$ (general $6\times 6$ bianisotropic or $3\times 3$ electric-only) inside a finite design region $\Omega$ of volume $V$ strictly restrict the jointly attainable pairs $`(a_i, e_i) = \bigl((I - S^\dagger S)_{ii},\,(I - S S^\dagger)_{ii}\bigr)`$ far beyond the passivity-only unit square $`[0, 1]^2`$.

## Main Theorems

1. **Proposition 1 & Lemma 1 (Passivity Baseline & Exact Generalized-Reciprocity Two-Scenario Formulation):** Proves passivity alone allows the full square $`[0, 1]^2`$ ($`\max|e_i - a_i| = 1`$) for $N \ge 2$; derives the exact coupled Lippmann–Schwinger representation of $`(a_i, e_i)`$ via $`S_W(\chi)^T = S_W(\chi^{\mathcal{R}})`$ ($`\chi^{\mathcal{R}} = \mathcal{P}\chi^T\mathcal{P}`$), the exact diagonal reciprocity identity $`\langle \tilde{\mathbf{v}}_i | (\phi_1 - \phi_2) \rangle = 0`$, and the universal volume-eigenvalue bound $`\rho_i = \|\mathbf{v}_i\|_{L^2(\Omega)}^2 \le \lambda_{\max}(\operatorname{Asym}\Gamma_0|_{\Omega}) \le \frac{k_0^3 V}{6\pi}`$.
2. **Theorem 1 & Corollary 1.1 (Material-Volume Single- and Multi-Channel Ceilings):** Proves $`a_i \le B(\eta_i) \le B\!\left(\frac{\zeta k_0^3 V}{6\pi}\right)`$ and $`e_i \le B(\tilde{\eta}_i) \le B\!\left(\frac{\zeta k_0^3 V}{6\pi}\right)`$ with $`B(\eta) = 4\eta/(1+\eta)^2`$ ($`\eta < 1`$) and $1$ ($`\eta \ge 1`$), saturated to $1.67\times 10^{-16}$ by a resonant subwavelength sphere, requiring universal minimum volume $`V \ge \frac{6\pi}{\zeta k_0^3}`$ for unity absorption/emission and tightening multi-channel majorization & total thermal emission.
3. **Theorem 2 & Lemma 2 (Exact Universal Material-Nonreciprocity Joint Envelope & Sharp $`\Delta_{\max}(\gamma)`$ at ALL Volumes $`V \in (0, \infty]`$):** Defining $`\gamma(\chi) = \frac{1}{2}\|(\operatorname{Asym}\chi^{\mathcal{R}})^{-1/2}(\chi - \chi^{\mathcal{R}})(\operatorname{Asym}\chi)^{-1/2}\|_{\mathrm{op}} = \gamma(\xi)`$ ($`\gamma \equiv \omega_c\tau`$ frequency-independently for magnetized Drude plasmas), proves the strictly convex universal envelope

   ```math
   \sqrt{(1 - a_i)(1 - e_i)} + \sqrt{1 + \gamma_{\max}^2}\,\sqrt{a_i e_i} \ge 1, \qquad |e_i - a_i| \le \Delta_{\max}(\gamma_{\max}) = \frac{2\sqrt{2s^* - 1}}{1 + s^*} < 1,
   ```

   with $`s^* = \frac{\sqrt{(1+\gamma_{\max}^2)(9+\gamma_{\max}^2)} - (1+\gamma_{\max}^2)}{4}`$ ($`\Delta_{\max}(1) = (\sqrt{5}-1)\sqrt{\sqrt{5}-2} \approx 0.6005662120`$). Valid for all geometries, all volumes $`V \in (0, \infty]`$, and even with arbitrary lossless reciprocal structures added; **saturated along the entire boundary curve** (gap $`\le 3.66 \times 10^{-15}`$) by a subwavelength gyrotropic sphere. Intersecting Theorems 1 & 2 gives the closed-form material-volume contrast ceiling $`\Delta_{\mathrm{mv}}(B(\eta_i), \gamma_{\max})`$ (Corollary 2.1).
4. **Theorem 3 (Channel Time-Reversal Symmetry & $`O(V^2)`$ vs $`O(V)`$ Scaling Dichotomy):** Proves $`|\mathrm{ext}_i - \widetilde{\mathrm{ext}}_i| \le 4\gamma_{\max}\zeta\rho_i\sqrt{1 - \tau_i^2}`$; for self-time-reversed channels ($`\tau_i = 1`$), $`\mathrm{ext}_i = \widetilde{\mathrm{ext}}_i`$ identically and $`|e_i - a_i| = O(\min(1, \gamma_{\max})(\zeta k_0^3 V)^2)`$, witnessed with verified slope $1.99960$ vs $0.99960$ (circular).
5. **Theorem 4 (Reactive-Power Dielectric Bound & Cholesky-Certified 10-Variable Coupled Dual SDP):** Combines all 8 global real+reactive self/cross conservation laws with the 2 exact diagonal-reciprocity constraints into a Cholesky-certified 10-variable convex dual SDP, beating optical-theorem-only bounds by $`> 1.5\times 10^5\times`$ on 19-voxel 3D gyrotropic dielectrics (within $2.5\%$ of 200 exact 3D binary structures) and tightening linear self-TR plasmonic contrast bounds by $14.6\times$.

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof of Proposition 1, Lemmas 1–2, Theorems 1–4, and Corollaries 1.1 & 2.1.
- [`verify_all.py`](verify_all.py): Independent 5-part `SymPy` + 50-digit `mpmath` + 3D full-wave coupled-dipole + 19-voxel 3D benchmark + Cholesky-certified dual SDP verification suite.
- [`verification_output.txt`](verification_output.txt): Verbatim output of `python3 -B verify_all.py` (0 violations across all 5 suites).
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
