# PC-003612: Rigorous Maxwell Derivation of Overlapping-Nonlocality and Lateral-Spreading Optical Thickness Bounds

**Claim:** **Full solution** providing a conjecture-free, first-principles Maxwell derivation of both the overlapping-nonlocality thickness/cut-area bounds and the lateral-spreading thickness enhancement bounds, together with sharp necessary-and-sufficient confinement, reciprocity, passivity/throughput, resonance-$Q$/loss, and dwell-time conditions and explicit full-wave counterexamples when each condition is dropped.

## Main Theorems

1. **Theorem 1A & Proposition 1A (Exact Cut-Factorization & Confinement Necessity):** Proves exact Redheffer star-product factorization across any separating plane $\Sigma_{\mathrm{full}} = \Sigma \cup \Sigma_{\mathrm{ext}}$, constructs an explicit exterior-bypass counterexample yielding $O(H_{\mathrm{ext}}/\lambda_0)$ cross-cut channels at zero slab thickness $h = 0$, and proves that open air cladding ($d_{\mathrm{in}} = d_{\mathrm{out}} = 0$) adds only $\alpha$ guided modes plus logarithmic creeping-wave $\epsilon$-rank $O(\ln(L/\Delta x)\ln(1/\epsilon))$.
2. **Theorem 1B (Exact Passivity–Reciprocity Cross-Cut Singular-Value Law):** Proves $C = C_{RL} + C_{LR} \le r$ rigorously under three sharp efficiency/reflection regimes **(E1)** $\sigma_{\mathrm{eff}} > \frac{1}{2}(1+\epsilon_r)$, **(E2)** one-sided cross-reflection/throughput bound, and **(E3)** two-sided cross-reflection/throughput bound, with explicit lossless 50/50 Y-splitter ($\sigma_{\mathrm{eff}} \le 1/2$) and nonreciprocal circulator counterexamples attaining $C = 2r$.
3. **Theorems 2A–2D & Proposition 2B (Ermakov–Pinney Collar Bound, Resonant-Tunneling Obstruction, 1D Bound, & Exact 2D $\frac{4\alpha}{\pi}$ Correction):**
   - Proves the exact Ermakov–Pinney collar energy–flux bound $s_{r+1}(S_{L\leftarrow R}) \le \min\bigl(\sqrt{2 Q_{\max}/\Psi(\kappa_{r+1}\Delta x)},\,\kappa_{r+1}/(k_0\sqrt{\varepsilon''_{\min}\Psi(\kappa_{r+1}\Delta x)})\bigr)$ ($\Psi(u) = \sqrt{\sinh^2(2u)-(2u)^2}$) valid for arbitrary internal cavities/scatterers.
   - Proves strict necessity of finite $Q_{\max}$ or $\varepsilon''_{\min} > 0$ via an explicit lossless sub-cutoff barrier ($N_{\mathrm{prop}}^{\mathrm{TM}} = 0$) simultaneously transmitting $C = 3$ orthogonal channels at $|T_m(\omega_0)| = 1.000000000$.
   - Proves the non-asymptotic 1D bound $h \ge \frac{(C - c_0)\lambda_0}{2\alpha n_{\max}\sqrt{1 + (\Lambda_{\mathrm{eff}}/(k_0 n_{\max}\Delta x))^2}}$ (plus contiguous $\Delta x = 0$ virtual guard-strip extension) and the exact 2D cut-area bound $A_{\mathrm{cut}} \ge \frac{C}{\pi\alpha}(\frac{\lambda_0}{n_{\max}})^2(1-o(1)) = \frac{4\alpha}{\pi}\cdot C(\frac{\lambda_0}{2\alpha n_{\max}})^2(1-o(1))$ (tighter by $1.2732\times$ at $\alpha = 1$ and $2.5465\times$ at $\alpha = 2$).
4. **Theorems 3A–3B & Proposition 3A (Lateral-Spreading Poynting–Dwell-Time & Sturm–Krein Bounds):** Proves $\bar{r}_{\mathrm{out}} - \bar{r}_{\mathrm{in}} \le \Gamma_{\mathrm{dwell}} h$ (forcing $h \ge \Delta\bar{r}/\Gamma_0 \gg C\lambda_0/(2\alpha n_{\max})$ even at $C = 1$ under bounded dwell time/broadband operation), constructs a full-wave 2D Maxwell TIR guided-mode-resonance counterexample ($T = 84.3\%$, $\Delta W = 3.76\,h$, $\Gamma_{\mathrm{dwell}} = 63.1$), and proves the resonance-immune $\mathrm{SL}(2,\mathbb{R})$ Sturm–Krein 1D layered-slab bound $|\phi_t(0) - \phi_t(k_{\max})| \le k_0 h(n_{\max} - \cos\theta_0) + 2\pi$.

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
