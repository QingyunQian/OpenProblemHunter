# PC-004313: Which Second Conserved Quantity Directs the Inverse Cascade of Driven Gravitational Waves?

## Verdict

**Neither $(E, Z)$ nor $(E, N)$ is conserved** by mode-to-mode transfer in the fully nonlinear driven gravitational-wave simulations of Ma et al. (PRL 136, 061401 / arXiv:2508.13294), and **neither two-constraint Fjørtoft argument accounts for the observed downward transfer** in frequency or angular multipole.

Instead, the failure is double-layered (both open-system Condition (C2) and isolated nonlinear-vertex Condition (C3) fail at $\mathcal{O}(1)$), and the observed downward transfer is set by explicit **non-conservative geometric and wave-scattering mechanisms**:

1. **Frequency downward transfer ($\ell=2$ driven Schwarzschild black hole, $3\omega \to 2\omega \to \omega$ in $\ell=6$ and $2\omega \to \omega$ in $\ell=4$):** Driven by **accretion-induced curvature-barrier lowering** as the accreting black hole mass $M(t) = M_i + \dot{M} t$ ($\dot{M} \propto A_i^2$, growing $>6\times$ because $|T_2(0.5)|^2 = 0.9845$) sequentially sweeps each harmonic across its QNM barrier threshold $M_{\mathrm{crit}}(\ell, n\omega) = (\omega_{\mathrm{QNM}}^{(\ell)} M)/(n\omega)$ in strict descending frequency order ($1.212\,M_i \to 1.618\,M_i \to 2.424\,M_i$), giving WKB exponential growth $\gamma \propto A_i^2$, unscreened perturbative saturation ($A_i^4, A_i^3$), and horizon-area dilution decay $M(t)^{-p}$ (with any co-acting four-mode parametric anti-damping also explicitly non-conservative and damped-barrier-selected).
2. **Angular multipole downward transfer ($\ell=6$ driven Schwarzschild & Minkowski spacetimes, $\ell=6 \to \ell=4, 2$ at frequency $\omega$):** Driven by **centrifugal/curvature-barrier asymmetry** ($|T_2(0.5)|/|T_8(0.5)| = 3.24 \times 10^9$ in Schwarzschild; $|T_6(2\omega)|/|T_6(\omega)| = 2.011 \times 10^4$, matching Ma et al.'s quoted $2\times 10^4$ to $0.5\%$; $|u_2(r=2)|/|u_8(r=2)| = 2.19 \times 10^6$ in Minkowski; radial turning-point suppression $r_{\mathrm{turn}}(\ell) = \sqrt{\ell(\ell+1)}/\omega$ for $\ell > \ell_0$), combined with **$SO(3)$ non-conservation of scalar $\sum\ell$** for axisymmetric ($m=0$) modes and coherent $2\omega + (-\omega) \to \omega$ difference-frequency down-conversion.
3. **Asymptotically flat weak-field $2\leftrightarrow 2$ regime far from horizons (separate regime):** Only when 3-wave couplings are absent and external fluxes vanish does $(E, N)$ hold; even there, $(E, N)$ drives **energy upward** ($\Delta E_{\mathrm{high}}/\Delta E_{\mathrm{low}} = 2.695 > 1$) and **wave action downward** ($\Delta N_{\mathrm{low}}/\Delta N_{\mathrm{high}} = 1.215 > 1$), while strongly violating $Z$ ($\Delta Z/Z_0 = +68.2\%$), and the multipole-space $(L, N)$ claim of arXiv:2512.08872 fails mathematically for axisymmetric ($m=0$) waves because $SO(3)$ Clebsch–Gordan coupling spreads across the full arcsine law $\langle L_{12}\rangle/(2\ell) \to 2/\pi$ with $P(L_{12}=2\ell) \to 0$.

## Contents

- `proof.md`: Complete analytical proofs (Theorems 1–4), quantitative comparison with Ma et al. (PRL 136, 061401), Lehner (arXiv:2608.03697), and Ianniccari et al. (arXiv:2512.08872), and full numerical synthesis.
- `verify_all.py`: Self-contained deterministic Python (`numpy`, `scipy`) verification suite covering all 6 independent analytical/numerical modules with automated assertions.
- `verification_output.txt`: Exact verbatim output of `verify_all.py` (all 6 modules and assertion gates passed in 46.1 s).
- `log.md`: Chronological research, derivation, debugging, and verification log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted chronological AI session transcript exported directly from the solver session log.
- `SHA256SUMS`: Cryptographic checksums for all tracked files in this directory.

## Reproducing Verification

```bash
python3 verify_all.py
```

Requires Python 3.10+ with `numpy` and `scipy`. Runs deterministically on CPU in ~30–50 seconds and exits `0` upon passing all assertions.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
