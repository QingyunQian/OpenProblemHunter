# PC-003612: Partial Maxwell Derivation of Overlapping-Nonlocality and Lateral-Spreading Optical Thickness Bounds

**Claim:** **Partial result** providing a first-principles Maxwell derivation of overlapping-nonlocality thickness/cut-area bounds and lateral-spreading thickness enhancement bounds under explicitly delimited confinement, reciprocity, passivity/throughput, $`z`$-invariant source-free collar, and $`Q_{\max}`$/loss/dwell-time assumptions (together with conditional/scaling extensions for contiguous apertures and 3D vector collars, an explicit lossless PEC-clad slab waveguide family linearly approaching the 1D thickness scaling, and counterexamples when assumptions are dropped). Achievability for general free-space-coupled multilayer target operators and unconditional non-asymptotic bounds for arbitrary 3D $`(x,y,z)`$-varying vector collars remain open.

## Main Results and Scope

1. **Theorem 1A & Proposition 1A (Cut-Factorization & Confinement Necessity):** Proves exact Redheffer star-product factorization across any separating plane $`\Sigma_{\mathrm{full}} = \Sigma \cup \Sigma_{\mathrm{ext}}`$, constructs an explicit exterior-bypass counterexample yielding $`O(H_{\mathrm{ext}}/\lambda_0)`$ cross-cut channels at zero slab thickness $h = 0$, and proves that open air cladding ($`d_{\mathrm{in}} = d_{\mathrm{out}} = 0`$) adds only $`g_p`$ fundamental guided modes plus logarithmic creeping-wave $`\epsilon`$-rank $`O(\ln(L/\Delta x)\ln(1/\epsilon))`$, where $`g_p \in \{1, 2\}`$ denotes the number of orthogonal polarizations.
2. **Theorem 1B (Passivity–Reciprocity Cross-Cut Singular-Value Law):** Proves $`C = C_{RL} + C_{LR} \le r`$ rigorously under three sharp efficiency/reflection regimes **(E1)** $`\sigma_{\mathrm{eff}} > \frac{1}{2}(1+\epsilon_r)`$, **(E2)** one-sided cross-reflection/throughput bound, and **(E3)** two-sided cross-reflection/throughput bound, with explicit lossless 50/50 Y-splitter ($`\sigma_{\mathrm{eff}} \le 1/2`$) and nonreciprocal circulator counterexamples attaining $C = 2r$.
3. **Theorems 2A–2D, Corollary 2C, & Propositions 2B–2C (Ermakov–Pinney Collar Bound, Resonant-Tunneling Obstruction, 1D/2D Cut Bounds, & Slab-Waveguide Achievability):**
   - **Proved non-asymptotically (Theorems 2A, 2C, requiring either an $`x`$-invariant decoupled collar—2D TM with $`1 \le \operatorname{Re}\varepsilon(z) \le n_{\max}^2`$ and uniform collar loss $\varepsilon'' \ge 0$, or lossless 2D TE $`\varepsilon(z)`$ / homogeneous lossy TE—or an arbitrary $`(x,z)`$-varying sub-cutoff 2D TM collar $`N_{\mathrm{prop}}^{\mathrm{TM}}(n_{\max}) = 0`$, $r = 0$, together with bounded $`Q_{\max}`$ or loss bound $`\varepsilon''_{\min} > 0`$):** Derives via strictly $`L^2`$-additive (zero-cross-term) longitudinal-gradient and unweighted electric energies the Ermakov–Pinney energy–flux bound on $`s_{r+1}(S_{L\leftarrow R})`$ (Theorem 2A Parts 1–2), demonstrates lossless $C=3$ sub-cutoff resonant tunneling when $`Q_{\max}`$ is unbounded and $`\varepsilon''_{\min}=0`$ (Proposition 2B), and proves the non-asymptotic 1D bound $`h \ge \frac{(C - c_0)\lambda_0}{2 g_p n_{\max}\sqrt{1 + (\Lambda_{\mathrm{eff}}/(k_0 n_{\max}\Delta x))^2}}`$ for $`g_p \in \{1, 2\}`$ orthogonal polarizations (Theorem 2C, matching the posed scale $`C\lambda_0/(2\alpha n_{\max})`$ of `arXiv:2605.24738` Sec. 3.5 when all transverse $`k`$-space modes up to $`n_{\max} k_0`$ are usable, i.e., $`\alpha = 1`$). Coupled multi-channel collars ($`N_{\mathrm{prop}} \ge 1`$) with spatially varying $`\operatorname{Im}\varepsilon(z)`$ or $`(x,z)`$-varying $`\varepsilon(x,z)`$ remain open.
   - **Conditional / heuristic scaling parts:** **Corollary 2C** (contiguous apertures $`\Delta x = 0`$) uses an $`O(\cdot)`$ Slepian guard-strip scaling estimate to obtain $`h \ge \frac{C\lambda_0}{2 g_p n_{\max}}(1 - O(\sqrt{\Lambda_{\mathrm{eff}}/C}))`$. **Theorem 2D** proves Eq. (3.17) non-asymptotically for rectangular cuts with uniform/separable $\varepsilon$, while the general 3D inhomogeneous vector collar count and Eq. (3.18) are conditional on the added positive-group-velocity assumption $`d\omega_m/d\beta > 0`$ and large-cut remainder $`\varepsilon_{\mathrm{2D}}`$:

     ```math
     A_{\mathrm{cut}} \;\ge\; \frac{C}{\pi g_p}\left(\frac{\lambda_0}{n_{\max}}\right)^2\big(1 - \varepsilon_{\mathrm{2D}}\big) \;=\; \frac{4}{\pi g_p}\cdot C\!\left(\frac{\lambda_0}{2 n_{\max}}\right)^2\big(1 - \varepsilon_{\mathrm{2D}}\big).
     ```

     Here $`\alpha \in (0, 1]`$ retains its posed definition in `arXiv:2605.24738` Sec. 3.5 as the **usable fraction of transverse wavevector space** ($`\alpha = 1`$ in the full-$`k`$-disk bound above), while $`g_p \in \{1, 2\}`$ counts orthogonal polarizations separately; for a single polarization ($`g_p = 1`$) at $\alpha = 1$, the circular 2D $`k`$-disk $`\pi(k_0 n_{\max})^2`$ vs the square box $`4(k_0 n_{\max})^2`$ accounts for the geometric factor $4/\pi \approx 1.2732$.
   - **Tightness / achievability status (Proposition 2C):** An explicit PEC-clad dielectric slab (or constant-$`z`$ planar Bragg-confined waveguide) of thickness $h$ routing its $`r = N_{\mathrm{prop}}`$ forward modes disjointly across $`x_0`$ saturates $`C = \frac{2 g_p n_{\max} h}{\lambda_0} + O(1)`$ linearly in $h$ at $100\%$ throughput; tight achievability for general free-space-coupled inhomogeneous multilayer targets remains open.
4. **Theorems 3A–3B & Proposition 3A (Lateral-Spreading Poynting–Dwell-Time & Sturm–Krein Bounds):** Proves $`\bar{r}_{\mathrm{out}} - \bar{r}_{\mathrm{in}} \le \Gamma_{\mathrm{dwell}} h`$ (forcing $`h \ge \Delta\bar{r}/\Gamma_0`$ even at $C = 1$ under bounded dwell time), constructs a full-wave 2D Maxwell TIR guided-mode-resonance counterexample ($`T = 84.3\%`$, $\Delta W = 3.76\,h$, $`\Gamma_{\mathrm{dwell}} = 63.1`$), and proves the resonance-immune $`\mathrm{SL}(2,\mathbb{R})`$ Sturm–Krein 1D layered-slab bound $`|\phi_t(0) - \phi_t(k_{\max})| \le k_0 h(n_{\max} - \cos\theta_0) + 2\pi`$.

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof of Theorems 1A–3B, Propositions 1A, 2B, 3A, 3C, and Corollary 2C.
- [`verify_all.py`](verify_all.py): Independent 6-suite `SymPy` + full-wave 2D Maxwell FD/transfer-matrix verification suite (0 violations).
- [`verification_output.txt`](verification_output.txt): Verbatim verification log.
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
