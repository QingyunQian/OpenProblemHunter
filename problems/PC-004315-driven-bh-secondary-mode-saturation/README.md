# PC-004315: What Ends the Secondary Growth of a Driven Gravitational Mode Around a Schwarzschild Black Hole?

## Verdict

The termination of the secondary exponential growth of the $(\ell=6, 2\omega)$ horizon tendicity—and the exact $A_i^4$ scaling of its secondary maximum—in the driven Schwarzschild black-hole simulations of Ma et al. (Phys. Rev. Lett. 136, 061401 / arXiv:2508.13294) is governed by **the third mechanism: black-hole mass accretion $M(t)$ ($\dot{M} = \beta A_i^2$) shifting the dimensionless frequency $2\omega M(t)$ across the $\ell=6$ curvature potential barrier after a fixed, $A_i$-independent number of $e$-folds of the $A_i^4$ forced response**.

Specifically, we prove four sharp analytical and numerical results:

1. **Rigorous Refutation of (H1) Local Nonlinear Self-Saturation (Theorem 1):** Any local self-saturating term $-\mu |\psi_6|^{2k}\psi_6$ ($k \ge 1$) balancing $\mathcal{O}(A_i^2)$ growth fixes the peak amplitude at $|\psi_6|_{\max} = (\gamma_0/\operatorname{Re}\mu)^{1/(2k)} A_i^{1/k}$ with exponent $1/k \le 1$, never $A_i^4$; achieving $A_i^4$ via a drive-dependent vertex $-\mu A_i^{2q}|\psi_6|^{2k}\psi_6$ would require an unphysical singular negative power $q = 1 - 4k \le -3$ absent from vacuum GR, and autonomous self-saturation approaches a monotone plateau rather than a sharp peak followed by $M(t)^{-5}$ decay.
2. **Rigorous Refutation of (H2) Parent-Mode Depletion (Theorem 2):** By exact Manley–Rowe action conservation, back-reaction from an $\mathcal{O}(A_i^4)$ daughter cannot deplete any parent mode of perturbative order $r \in \{1,2,3\}$ until $|\psi_6| \sim \mathcal{O}(A_i^r) \gg A_i^4$. Directly in Ma et al.'s numerical-relativity data, the linear pump $(\ell=2,\omega)$ exceeds $|\mathcal{E}_{6,2\omega}|_{\mathrm{peak}}$ by $504\times$ at $A_i=1.2\times 10^{-3}$ and $1.91\times 10^5\times$ at $A_i=2\times 10^{-4}$ (energy ratio $3.64\times 10^{10}$), and obeys the exact linear Hawking–Hartle / Gauss–Codazzi horizon-area dilution law $|\mathcal{E}_{2,\omega}| M(t)^3 = \frac{\sqrt{6\pi \dot{M}}}{\omega} = 0.1436$ to $0.77\%$ across a $4\times$ mass growth—demonstrating zero pump depletion.
3. **Exact $A_i$-Invariant Mass-Collapse Law (Theorem 3):** Whenever both $\dot{M}(t) = \beta(\omega M) A_i^2$ and $\frac{d}{dt}\ln|\mathcal{E}_{6,2\omega}| = g(\omega M) A_i^2$ scale linearly with the absorbed flux $A_i^2$, reparameterizing time by $x(t) = \omega M(t)$ cancels $A_i^2$ identically: $|\mathcal{E}_{6,2\omega}(M)| = A_i^4 F_{6,2\omega}(\omega M)$. Every intermediate-$A_i$ run therefore experiences the same $A_i$-independent amplification $e^{N_e}$, reaches its maximum at the same critical mass $M_{\mathrm{peak}}/M_i$ ($t_{\mathrm{peak}} - t_{\mathrm{eff}} \propto A_i^{-2}$), and fixes $|\mathcal{E}_{6,2\omega}|_{\mathrm{peak}} \propto A_i^4$. Direct extraction of Ma et al.'s Fig. 3 and SM Fig. 1 collapses all amplitude curves onto a single universal curve peaking at $M_{\mathrm{peak}}/M_i = 1.2265 \pm 0.0030$ ($0.25\%$ relative spread across $A_i \in [3, 7]\times 10^{-4}$).
4. **Sharp Physical Resolution Within (H3) — Accretion-Driven Curvature-Barrier Lowering (H3b) Over Damped Four-Mode Parametric Instability (H3a) (Theorem 4):**
   - A genuine four-mode parametric anti-damping instability (H3a) faces a **$491.7\times$ open-system radiative-damping obstruction**: the exact fundamental $\ell=6$ Schwarzschild QNM decay rate is $|\omega_I^{(6)}| = 0.09527/M_i$ (Leaver continued fraction), compared to the measured growth rate $\gamma = 1.938\times 10^{-4}/M_i$ at $A_i = 2\times 10^{-4}$. A threshold-damped instability $\gamma = \kappa A_i^2 - \Gamma_6$ cannot produce threshold-free $\gamma \propto A_i^2$ scaling and has the opposite sign of curvature in $\gamma/A_i^2$ vs. $A_i$ (NR $\gamma/A_i^2$ rises by $+18.5\%$ as $A_i$ decreases from $4\times 10^{-4}$ to $2\times 10^{-4}$).
   - Instead, **accretion-driven curvature-barrier lowering of the forced 4th-order exterior wave (H3b)**, $|\mathcal{E}_{6,2\omega}^{\mathrm{hor}}(M)| \propto A_i^4 |T_6(2\omega M)| M^{-5}$ (plus the near-horizon local tidal floor), predicts with **zero free dynamical growth parameters**:
     - the peak mass $M_{\mathrm{peak}}/M_i = 1.245$ vs. NR $1.227$ ($+1.51\%$), and simultaneously $(\ell=4,\omega)$ at $1.700$ vs. NR $1.719$ ($-1.12\%$) and $(\ell=6,\omega)$ at $2.530$ vs. NR $2.544$ ($-0.56\%$);
     - the exact window-averaged exponential growth rates $\gamma/A_i^2 = 4595, 4526, 4350$ vs. NR $4844, 4226, 4088$ (ratios $0.95\text{–}1.07$), including the upward drift as $A_i$ decreases;
     - the post-peak algebraic decay $|\mathcal{E}_{6,2\omega}| \propto M^{-5}$ (NR $M^{-4.84}$), the universal decay law $p(\Omega = m\omega) = 2m + 1$ across all nine harmonics, the interference V-dip in $(\ell=6,\omega)$ at $M/M_i = 1.96$ (NR $1.97$), the multi-frequency peak-time ratios at $\omega M_i = 0.4, 0.6$ ($\le 5\%$ error), complete suppression at $\omega M_i = 1.5$ (where $2\omega M_i = 3.0 \gg 1.212$), absence in Minkowski space, and the apparent $A_i \approx 2\times 10^{-4}$ "transition" as the finite simulation-duration horizon $T_{\max} = 11{,}000\,M_i$ ($A_{\mathrm{peak}} = 2.39\times 10^{-4}$).
   - Direct **1+1D coupled nonlinear Schwarzschild Zerilli PDE evolutions** reproduce the exact $A_i^{3.96}$ peak scaling, $A_i^{1.98}$ growth rate, invariant peak mass $M_{\mathrm{peak}}/M_i = 1.270 \pm 0.008$, $M^{-5.25}$ decay, and descending-frequency cascade under dynamic $M(t)$, while proving that **freezing $M(t) \equiv M_i$ eliminates the secondary growth completely** (late/early ratio $0.99998$, even with an explicit four-mode coupling term active).

## Contents

- `proof.md`: Complete analytical proof (Theorems 1–4), exact Hawking–Hartle / Gauss–Codazzi horizon-tendicity derivation, quantitative NR data-collapse audit against Ma et al. (PRL 136, 061401), two-component interference analysis, and 1+1D coupled Zerilli PDE verification.
- `verify_all.py`: Self-contained deterministic Python (`numpy`, `scipy`) verification suite covering all 7 analytical/numerical modules with automated assertions.
- `verification_output.txt`: Exact verbatim output of `verify_all.py` (`ALL 7 MODULES AND ASSERTIONS PASSED`).
- `log.md`: Chronological research, derivation, debugging, and verification log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted chronological AI session transcript exported directly from the solver session log.
- `SHA256SUMS`: SHA-256 checksums for all tracked files in this directory.

## Reproducing Verification

```bash
python3 verify_all.py
```

Requires Python 3.10+ with `numpy` and `scipy`. Runs deterministically on CPU in under 1 minute and exits `0` upon passing all assertions.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
