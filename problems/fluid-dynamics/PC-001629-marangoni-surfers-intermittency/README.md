# PC-001629 · Absence of intermittency in the direct cascade of Marangoni surfers

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-001629) · full solution

**Answer: No.** The collision-limited small-scale cutoff (absence of a viscous-like dissipation range) suggested by Bourgoin et al. (Phys. Rev. X 10, 021065, 2020) is **not** what suppresses intermittency in the dilute Marangoni-surfer assembly.

Instead, exact 6-digit re-analysis of Bourgoin et al.'s original vector data (`SpE_30.pdf`, `Sau_30.pdf`, `PDF_VxVyAxAy_V29.pdf`), three analytical theorems (Theorems 1–3), eight scale-separated 2D chemical-PDE + inertial Marangoni-surfer interventions (`M0`–`M7`, pushed to order $p=8$ with block-bootstrap standard errors), and six positive controls (`C1a`–`C1b`, `C2a`–`C2d`) prove a complete $2\times 2$ factorial resolution:

1. **No multiplicative direct energy cascade exists**: The fluid flow is experimentally non-turbulent, and by our exact **Pair-Kinetic Energy-Flux Identity (Theorem 1)** ($r^{d-1} g(r) S_{av}(r) = -d\Pi/dr$, live correlation $+0.991\text{ to }+0.999$), Bourgoin et al.'s experimental $S_{av}(r)$ is a short-range $(+,-)$ chemical-wake interaction dipole (positive for $r \le 6.2\,\mathrm{mm}$, negative only in $r \in [6.8, 13.9]\,\mathrm{mm}$, and mean $+0.00250 > 0$ across $r \in [15.3, 22.9]\,\mathrm{mm}$) rather than a scale-independent direct-cascade plateau $-2\epsilon$.
2. **Single-scale correlation crossover + anti-intermittent repulsive tail truncation**: Across Bourgoin et al.'s outer window $[10.3, 23.0]\,\mathrm{mm}$ ($2.23\times$), flatness stays constant ($F_4 \in [7.80, 8.26]$, close to the leptokurtic uncorrelated baseline $F_4(\infty) = 7.54 \pm 0.13$, with non-concave ESS $\zeta_n/\zeta_3 = 0.704, 1.000, 1.349, 1.756$), trivially yielding apparent $S_n^\parallel \propto r^{n/3}$ (Theorem 2). Across the inner half $[6.2, 10.3]\,\mathrm{mm}$, chemical repulsion truncates fast-pair tails and drives a **$2.86\times$ anti-intermittent plunge** of $F_4(r)$ from $8.23$ down to sub-Gaussian $2.88$ ($\mu_4 = -2.11$, strictly convex $\zeta_n$) — mathematically forbidden for any asymptotic scale-invariant turbulent cascade and directly reproduced by our bursty Langmuir simulation (`M0`).
3. **Direct falsification in both directions**:
   - *Adding a viscous dissipation range to Marangoni surfers* (`M2`–`M5`) never generates inertial-range multifractality: continuum viscous smoothing (`M5`) keeps $\mu_4 = +0.067 \pm 0.011$, while short-range pairwise viscosity/lubrication (`M2`, `M4`) produces only a localized one-sided incoming/outgoing bimodal braking peak ($\mathrm{Sk} = -2.36$, sub-Gaussian outgoing branch $F_4^+ = 1.82$, exact Theorem 3 match to $0.000\%$) whose spatial reach collapses when single-particle memory $\ell_{\mathrm{mem}}$ shrinks (`M3`: $\mu_4$ drops $+0.193 \to +0.076$).
   - *Replacing a viscous cutoff by hard-core disk collisions in a genuine intermittent direct cascade* (`C1b`, `C2b`, `C2d`) **never suppresses intermittency** — in our divergence-free K62 multifractal cascade ($\mu=0.45$), hard-core collisions at $D=5\,\mathrm{mm}$ yield strictly *stronger* intermittency ($\mu_4 = +0.217 \pm 0.019$, $F_4(5.4\,\mathrm{mm}) = 10.82$, ESS $\zeta_4/\zeta_3 = 1.260 \pm 0.008$) than a viscous cutoff at $\eta=12\,\mathrm{mm}$ ($\mu_4 = +0.092 \pm 0.021$, $F_4(5.4\,\mathrm{mm}) = 3.83$), while a non-intermittent K41 Gaussian flow with viscous cutoff (`C2c`) stays strictly non-intermittent ($\mu_4 = +0.017 \pm 0.014$, ESS $\zeta_4/\zeta_3 = 1.330 \pm 0.003$).

## Files and Reproduction

- [proof.md](proof.md): Complete analytical proofs (Theorems 1–3), exact PRX 2020 vector re-analysis, surgical intervention results, positive controls, and falsifiable experimental predictions.
- [sim_suite.cpp](sim_suite.cpp): Self-contained C++17+OpenMP simulator (zero external libraries) running all 14 deterministic simulations (`M0`–`M7`, `C1a`–`C1b`, `C2a`–`C2d`).
- [verify_all.py](verify_all.py): Standard-library-only Python 3 independent verifier compiling and running `sim_suite.cpp` and checking all 5 quantitative gates (`python3 verify_all.py`).
- [verification_output.txt](verification_output.txt): Full verbatim output of `python3 verify_all.py` (`ALL 5 VERIFICATION GATES PASSED`).
- [log.md](log.md): Chronological research and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory exported directly from the solver session transcript.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
