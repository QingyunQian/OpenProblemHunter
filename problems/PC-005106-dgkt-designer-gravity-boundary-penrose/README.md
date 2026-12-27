# PC-5106 (`PC-005106`): Boundary Interpretation of Designer-Gravity Penrose Violations in Skew-Whiffed DGKT

Complete analytic and numerically verified resolution of Physics Commons open problem **PC-5106** (`PC-005106`), originally posed from N. Engelhardt and R. Nally, *Cosmic Censorship in the Landscape of SUSY-Broken AdS Vacua*, `arXiv:2611.21722` (2026).

## Main Results

1. **Exact Consistent Truncation & Sharp Bulk–Boundary Critical Threshold:**
   Along the tachyonic geodesic connecting the skew-whiffed nonsupersymmetric DGKT $\mathrm{AdS}_4$ vacuum $q_0$ ($m^2 L^2 = -2$) to the global IR minima $q_\pm$ ($\phi = \pm \phi_{\mathrm{IR}} = \pm\sqrt{\frac{7}{2}}\ln\frac{1+\sqrt{5}}{2} \approx \pm 0.900265$), the eight-field F-term potential admits an **exact totally geodesic one-field consistent truncation** ($\nabla_\perp V \equiv 0$, transverse Hessian $m_\perp^2 L^2 \ge 18$ everywhere along the geodesic) with closed-form scalar potential
   $$
   L^2 V(\phi) = 4\cosh^7\!\left(\sqrt{\frac{2}{7}}\,\phi\right) - 7\cosh^5\!\left(\sqrt{\frac{2}{7}}\,\phi\right).
   $$
   The unique holographic RG domain-wall fake superpotential $P_c = P_-^{\mathrm{IR}}$ fixes the **exact critical cubic multitrace coupling**
   $$
   s_c = 0.91917004\ldots \;\in\; \left(\frac{4}{5},\; 1\right).
   $$
   Gluing $P_c(|\phi|)$ to $P_{\mathrm{IR}} = L^{-1}\sqrt{25\sqrt{5}/48}$ for $|\phi| \ge \phi_{\mathrm{IR}}$ constructs a global $C^1$ weak fake superpotential proving the Positive Mass Theorem (PMT) and spherical AdS Penrose inequality (PI) for all $|f| \le s_c$ in the tachyon truncation. Conversely, our **Collar-Gluing Converse Theorem** constructs smooth, untrapped-exterior negative-mass and $\mathcal{R} > 1$ initial data for every $|f| > s_c$ (verified explicitly at $f = 0.95 < 1$ and $f = 1$). Combined with the eight-field bound $|f| \le 4/5$ of `arXiv:2611.21722`, this establishes the rigorous eight-field bracket $\frac{4}{5} \le f_{\mathrm{crit}}^{\mathrm{8D}} \le s_c = 0.91917004\ldots < 1$.

2. **Absence of Super-Entropic Static Hairy Black Holes:**
   Across all horizon radii $r_0 > 0$, $-\beta_{\mathrm{BH}}(\alpha; r_0)/\alpha^2$ decreases strictly monotonically to $s_c$. Consequently, no static spherical hairy black holes exist for $|f| \le s_c$, and for $|f| > s_c$ the unique static hairy black hole is a sub-entropic sphaleron ($M_{\mathrm{hairy}} > M_{\mathrm{SAdS}}(r_0)$, $S_{\mathrm{hairy}} < S_{\mathrm{SAdS}}$). Thus Schwarzschild–AdS uniquely maximizes static horizon area at every mass, resolving the caveat in `arXiv:2611.21722` Sec. 3.4.

3. **3D Boundary Observables, Microcanonical Entropy Comparison, & Microscopic 3D Large-$N$ QFT:**
   In the **alternate ($\Delta_- = 1$) quantization** on $\mathbb{R}\times S^2$, $\beta = f\alpha^2$ adds the classically marginal cubic triple-trace potential $w(\alpha) = \frac{f}{3}\alpha^3$, shifting the large-$N$ boundary effective potential to $\mathcal{V}_f(\alpha) = W_0(\alpha) + \frac{f}{3}\alpha^3$ and the fixed-entropy energy to $E_{\min}(S, \alpha; f) = E_{\mathrm{SAdS}}(S) + \frac{1}{2 G_N L^2}[W_0(\alpha; r_0(S)) + \frac{f}{3}\alpha^3]$.
   - For $|f| \le s_c$ (hence all $|f| \le 4/5$): $\inf_\alpha \mathcal{V}_f(\alpha) = 0$, $E \ge 0$, and the microcanonical simple-entropy excess $\Delta S_{\max}(E; f) \equiv \sup_{\mathrm{Tr}(\rho H_f)=E} S^{\mathrm{simple}}[\rho] - S_{\mathrm{SAdS}}(E) = 0$ (uniquely attained at $\alpha = 0$).
   - For $|f| > s_c$ (hence $f = 1$): $\inf_\alpha \mathcal{V}_f(\alpha) = -\infty$ past a finite sphaleron barrier; condensate–thermal energy arbitrage releases negative cubic potential energy into chaotic thermal excitations, driving $\Delta S_{\max}(E; f) = +\infty$ (and producing finite-entropy states at $E \le 0$). At $f = 1$, $r_0 = 1$, $\alpha = -3$, the fixed-horizon boundary potential predicts $M_{\min} = 1.767489$ ($\mathcal{R}_{\max} = 1.13378$), matching `arXiv:2611.21722` ($M = 1.773833$, $\mathcal{R} = 1.12960$) to $0.36\%$, while at $f = 4/5$ it yields $M_{\min} = 3.567489 > 2$ ($\mathcal{R}_{\max} = 0.58136 < 1$).
   - An explicit microscopic 3D large-$N$ QFT—the **3D critical Gross–Neveu CFT on $\mathbb{R}\times S^2$** with $\mathbb{Z}_2$-odd $\Delta_- = 1$ primary $\sigma$ and marginal cubic deformation $\frac{4}{3}N\lambda\sigma^3$—is solved analytically from 3D path integrals without bulk input, proving $S_{\mathrm{GN}}(E, \sigma; \lambda) < S_{\mathrm{GN}}(E, 0)$ for all $|\lambda| \le 1$ and $S_{\mathrm{GN}}(E, \sigma; \lambda) \sim 4N\Phi_S(\tau_*(\lambda))|\sigma|^2 \to +\infty$ for $|\lambda| > 1$, and matching both $S_{\mathrm{SAdS}}(T)$ and $s_c = 0.91917004$ via the normalization-independent CFT invariant $\mathcal{J} = A_3\sqrt{c_{\mathrm{th}}}/A_2^{3/2}$.

4. **Regime of Validity:**
   Alternate ($\Delta_- = 1$) quantization in the large-$F_4$-flux ($n \gg 1$), D6-free skew-whiffed DGKT sector: $N_{\mathrm{eff}} \sim L^2/G_N \sim n^{9/2} \gg 1$, $M_{\mathrm{KK}} L \sim n^{1/2} \gg 1$, $g_s \sim n^{-3/4} \ll 1$, $|\phi| < \phi_{\mathrm{IR}} \approx 0.9003$, $|\alpha| \ll M_{\mathrm{KK}} L$, holding globally in time for $|f| \le s_c$ and on the pre-crunch Wheeler–DeWitt patch for $|f| > s_c$.

## Files

- `proof.md` — Complete self-contained mathematical and physical proof (Theorems 1.1, 3.1, 3.2, 3.3, 5.1, Lemma 5.1, and verified references).
- `verify_all.py` — Independent Python verification script executing 7 quantitative test suites with zero warnings.
- `verification_output.txt` — Exact captured output of `python3 verify_all.py`.
- `log.md` — Chronological derivation and verification work log.
- `trace/session_trajectory_redacted.jsonl` — Redacted session trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files.

## Reproduction

```sh
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
