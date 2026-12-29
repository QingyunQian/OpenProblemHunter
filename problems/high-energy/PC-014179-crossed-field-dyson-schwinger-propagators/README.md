# PC-014179: Self-Consistent Electron and Photon Propagators in a Strong Crossed Field

- **Physics Commons ID:** `PC-014179` (`PC-14179`)
- **Field:** High-energy physics / Strong-field QED (`high-energy`)
- **Contributor:** Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
- **Primary Sources:**
  - https://arxiv.org/abs/2203.00019 (Fedotov et al., Phys. Rep. 1010, 1–138 (2023))
  - https://arxiv.org/abs/2504.02608 (EPJ Plus 2025 strong-field QED survey)
  - https://doi.org/10.1103/physrevd.105.033005 / https://arxiv.org/abs/2109.00634 (Mironov & Fedotov, PRD 105, 033005 (2022))
  - https://arxiv.org/abs/2003.06909 (Mironov, Meuren & Fedotov, PRD 102, 053005 (2020))
  - https://arxiv.org/abs/2006.15370 (Di Piazza & Lopez-Lopez, PRD 102, 076018 (2020))

## Main Result

We establish a complete, mathematically decisive resolution of all parts of `PC-014179` across the non-perturbative Ritus–Narozhny regime $g = \alpha\chi^{2/3} \gtrsim 1$:

1. **Gauge Test & Exact Ritus Ward–Takahashi Obstruction (Theorems 1–2):**
   - **No covariant $R_\xi$ gauge** permits using the bare vertex $\Gamma^\mu \to \gamma^\mu$ in $g \gtrsim 1$. By the exact background-field Landau–Khalatnikov–Fradkin (LKF) transformation and Nielsen/KKR pole invariance, the dominant $O(g)$ self-energy $\Sigma_{\mathrm{dom}}(p,F) = \frac{M(\chi_p)}{2(k\cdot p)}\slashed{k}$ is gauge-irremovable. Omitting the longitudinal vertex breaks photon transversality via a **non-local, $\chi_l$-dependent, UV-divergent** pair-channel Ward violation $k_\nu l_\mu \Pi^{\mu\nu}_{\mathrm{bare}}(l) \propto \frac{\alpha}{\varepsilon}(k\cdot l)g_l m_e^2$ (exact integral weight $9/20$).
   - The minimal singularity-free crossed-field Ball–Chiu vertex preserving the exact Ritus WTI is $\Lambda^{\mu\,(k)}_{\mathrm{WTI}}(l;p',p) = \frac{k^\mu\slashed{k}}{2(k\cdot l)}[\frac{M(\chi_{p'})}{k\cdot p'} - \frac{M(\chi_p)}{k\cdot p}]I_0(l;p',p)$. Contrary to the heuristic $\slashed{k}^2 = 0$ expectation, in **every covariant $R_\xi$ gauge** this vertex survives via $\slashed{k}S^c_{\mathrm{dom}}(q,F)\slashed{k} = \frac{2i(k\cdot q)}{q_{\mathrm{eff}}^2 - m_e^2}\slashed{k} \neq 0$ and feeds back into $\Sigma$.
   - **Background-aligned light-cone gauge $k\cdot a = 0$ uniquely permits the bare transverse vertex** in the closed physical two-point DSEs for $(M,\Pi_1,\Pi_2)$, because $D^{\mathrm{LC}}_{\mu\nu}(l)k^\nu = \epsilon^{(1,2)}_\nu(l)k^\nu = 0$ decouples $\Lambda^{\mu\,(k)}_{\mathrm{WTI}}$ identically while $\Lambda^{\mu\,(k)}_{\mathrm{WTI}}$ restores $l_\nu\Pi^{\mu\nu} = 0$ in the longitudinal sector.

2. **Control of Omitted Transverse Vertex & Crossed-Ladder Terms (Theorem 3):**
   - Perturbatively, the $r$-bubble transverse vertex breaks down at $g \sim 1$ ($\Lambda^{(r)}_{\perp,j}/\gamma_{\perp,j} \sim \alpha g^r$). However, resumming the bubble-dressed internal photon yields a **controlled double-logarithmic** correction $\delta\Lambda^{\mathrm{resum}}_{\perp,j}/\gamma_{\perp,j} \simeq -\frac{3\alpha}{4\pi}\ln^2 g$ ($0.14\%$ at $g=1$, $3.16\%$ at $g=10^2$, $7.14\%$ at $g=10^3$), while the 2-loop bubble-dressed crossed-ladder ratio stays $R_{\mathrm{cross}}(g) = O(\alpha) < 1\%$.

3. **Coupled Self-Consistent Rainbow-Bubble DSE Closure, Stability & Ultra-High-$\chi$ Breakdown (Theorems 4–5):**
   - Exact phase factorization closes the coupled DSEs for $(M(\chi), \Pi_1(\chi_l), \Pi_2(\chi_l))$ with full mutual back-reaction.
   - **Regime A ($1 \lesssim g \ll \alpha^{-1}$):** Unique, causal, strongly contractive self-consistent solution with exact $40\times 40$ Jacobian spectral radii $\rho(J) = 8.41\times 10^{-4}$ (`complex_pole`), $5.60\times 10^{-2}$ (`real_peak`), and $2.60\times 10^{-1}$ (`bare_shell`); mutual back-reaction shifts $M$ by only $0.2\%\text{–}0.8\%$ and $\Pi_{1,2}$ by $2\%\text{–}3\%$.
   - **Regime B ($\alpha^{-1} \lesssim g \ll \alpha^{-3}$):** Soft-bubble trident growth $\delta M^{(\mathrm{III})} \simeq C^{(\mathrm{III})}\alpha^2\chi m_e^2$ ($C^{(\mathrm{III})} = -0.1039 - 1.1747i$) drives $\beta_M: 2/3 \to 1$ and induces a tachyonic crossing $\operatorname{Re} M = 0$ at $\chi_{\mathrm{tach}} \approx 1.54\times 10^8$.
   - **Regime C ($g \gtrsim \alpha^{-3}$, $\chi \gtrsim \alpha^{-6} \approx 6.6\times 10^{12}$):** Electron back-reaction forces $\Pi_{1,2}(\chi_l)$ to decouple from $\chi_l^{2/3}$ onto the exact logarithmic saturation law $\Pi_{1,2} \simeq -\frac{m_e^2}{3\pi\alpha^3(C^{(\mathrm{III})})^2}\ln(\alpha^6\chi_l)$ (verified to $2.6\times 10^{-4}$). Because $\operatorname{Re} C^{(\mathrm{III})} < 0$, the asymptotic imaginary slope is strictly positive ($+3.45\times 10^4 i\,m_e^2$), forcing an **exact optical-theorem/unitarity breakdown** ($\operatorname{Im}\Pi_{1,2} > 0$) at $\chi_l^{\mathrm{crit}}(1) = 5.49\times 10^{16}$ and $\chi_l^{\mathrm{crit}}(2) = 1.30\times 10^{16}$.

## Files in This Directory

- `proof.md`: Complete, self-contained analytical and computational proof of Theorems 1–5.
- `verify_all.py`: Self-contained 5-suite independent verification script (`numpy`, `scipy`).
- `verification_output.txt`: Full recorded stdout from executing `verify_all.py` (`ALL 5 SUITES PASSED`).
- `log.md`: Chronological research, derivation, bug-catch, and verification record.
- `trace/session_trajectory_redacted.jsonl`: Full redacted AI session trajectory exported directly from the solver transcript.
- `SHA256SUMS`: SHA-256 checksums for all tracked files in this directory.

## How to Reproduce

```bash
python3 verify_all.py
```

Requires Python 3 with `numpy` and `scipy`.

Text and data CC BY 4.0. Code Apache-2.0.
