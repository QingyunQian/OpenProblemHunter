# PC-002390 — First-Principles Dissipative Nonlocal Metallic Permittivity for Strongly Evanescent s-Polarized Wave Reflection

> **Result Type — Partial (Negative) Result:** This submission derives causal, passive, dissipative first-principles nonlocal metallic responses (Boltzmann–Chambers, diffuse Wiener–Hopf, and quantum Lindhard–Mermin / Kliewer–Fuchs) and proves model-independent passivity bounds (Theorems 1–4 & Proposition 5). In both experimental regimes, these derived microscopic responses **reduce essentially to local Drude theory** and do **not** reproduce either Dhital et al.'s (2026) magnitudes or the precision Au–Au Casimir data. Both the **$`8.9\%\text{--}41.3\%`$ amplitude discrepancy** and the **Au–Au Casimir discrepancy remain unexplained** by these microscopic nonlocal responses.

## Summary of Results

1. **Unconditional — First-Principles Dissipative, Causal, Nonlocal Metallic Response:** Derived both semiclassical Boltzmann–Chambers (`BC`) and gauge-invariant quantum Lindhard–Mermin / Kliewer–Fuchs (`KF`, including exact equilibrium quantum Landau orbital diamagnetism $`\chi_L = -1.8972 \times 10^{-6}`$ for Cu and $-3.5561 \times 10^{-6}$ for Au) under specular half-space, specular finite slab ($`D = 2.5\,\mathrm{cm}`$), and diffuse Wiener–Hopf (`WH`) boundary prescriptions—satisfying upper-half-plane analyticity, Onsager symmetry ($`\le 2.23\times 10^{-16}`$), strict passivity, Matsubara Kramers–Kronig ($`9.70\times 10^{-15}`$), exact $`f`$-sum rule ($`5.74\times 10^{-15}`$), and exact extreme anomalous ratio $`Z_s^{\mathrm{diff}}/Z_s^{\mathrm{spec}} = 9/8`$ (to $`3.97\times 10^{-15}`$).
2. **Unconditional Theory vs. Sign-Conditional Exclusions (Theorems 1–3):**
   - **Theorem 1 (Unconditional):** By Poynting's theorem, every passive linear planar medium obeys $`\operatorname{Im} R_s(\omega, k_\parallel) \ge 0`$ for all $`\omega > 0, k_\parallel > \omega/c`$ in $`\exp(-i\omega t)`$ (clarifying the scope of Gralak et al. 2015).
   - **Theorem 2 (Analytical Bound Unconditional; Exclusions Sign-Conditional):** For every passive nonmagnetic permittivity under specular half-space, specular finite slab of any $`D > 0`$, or diffuse Wiener–Hopf, $`R_s \in \mathcal{Q}_2`$ ($`\operatorname{Re} R_s \le 0, 0 \le \operatorname{Im} R_s \le 1, |R_s| \le 1`$), bounding $`\operatorname{Im} B_x^{(r)}(h, x) \le \mathcal{U}(x, h) \in [0.0376, 21.2532]\,\mathrm{nT}`$. **Only if** Dhital et al.'s reported positive sign of $`\operatorname{Im} B_x^{(r)} \in [+19.16, +108.74]\,\mathrm{nT}`$ is taken at face value in $`\exp(-i\omega t)`$, this bound is exceeded by **$`4.1\times\text{–}649.1\times`$ at $`12\,\mathrm{Hz}`$** and **$`116.8\sigma\text{–}405.5\sigma`$ at $`50\,\mathrm{Hz}`$**.
   - **Theorem 3 (Sign-Conditional):** Solving the exact convex minimax LP over all 30 $`(h, x)`$ profiles per frequency (with tail bound $`\le 1.57\times 10^{-66} M\,\mathrm{nT}`$) excludes passive reflection functions with $`0 \le \operatorname{Im} R_s \le M = 10^6`$ at **$`\ge 18.56\sigma`$ ($`12\,\mathrm{Hz}`$) to $\ge 101.71\sigma$ ($`50\,\mathrm{Hz}`$)** *conditional on taking the reported positive sign of $`\operatorname{Im} B_x^{(r)}`$ at face value*.
3. **Unconditional — Passivity Violation of KM (2022) & Scale Separation (Theorem 4 & Proposition 5):** Proves Klimchitskaya–Mostepanenko's phenomenological $`\varepsilon_T^{\mathrm{KM}}`$ emits active energy ($`\operatorname{Im}\varepsilon_T^{\mathrm{KM}} < 0`$) for all $`k > \gamma/v^{\mathrm{Tr}}`$ ($`k_c = 8.195\times 10^6\,\mathrm{m}^{-1}`$ in Cu, $1.992\times 10^7\,\mathrm{m}^{-1}$ in Au) and collapses Cu to a lossless Meissner mirror at $12\text{--}50\,\mathrm{Hz}$ (failing Dhital et al.'s $`|B_x^{(r)}|`$ magnitudes $13\times$ worse than Drude, $`\chi^2/\mathrm{dof}|B| = 845.5`$ vs. $`64.9`$), while microscopic Cu nonlocality shifts $`R_s`$ by only $1.32\text{--}3.39\times 10^{-12}$ (specular BC), $4.14\text{--}5.05\times 10^{-7}$ (diffuse WH), and $2.09\text{--}3.52\times 10^{-7}$ (quantum KF), i.e., $\le 2.1\times 10^{-4}\,\mathrm{nT}$.
4. **Dual-Regime Confrontation & Data-Consistent Phase-Convention Hypothesis:**
   - **Regime A (Dhital et al. 2026, 150 complex + 60 phase points):** BC/KF/WH reduce to local Drude ($`\chi^2/\mathrm{dof}|B| = 64.9`$, $+8.9\%\text{--}41.3\%$ excess); 3D axisymmetric finite-disk modeling ($`R = 16.9\,\mathrm{cm}`$) shifts $`|B|`$ by only $+0.13\%\text{--}1.24\%$. In Sec. IV of arXiv:2611.25856, Dhital et al. explicitly state that the lock-in phase sign and value were tested with known $RC$ and $RL$ circuits; because their published text does not specify which time-harmonic convention ($`e^{+i\omega t}`$ vs. $`e^{-i\omega t}`$) was used for the expected calibration signs, we present $`\varphi_{\mathrm{Maxwell}}^{(r)} = -\theta_{\mathrm{SR830}}`$ strictly as a **data-consistent phase-convention hypothesis** (not an established error). Under that hypothesis, median $`|\Delta\varphi|`$ drops from $43.29^\circ \to 0.98^\circ$ and Fig. 5 $\chi^2/\mathrm{dof}$ drops from $22824.1 \to 13.9$, while the **$`8.9\%\text{--}41.3\%`$ amplitude discrepancy remains unexplained**.
   - **Regime B (100 Au–Au Casimir points: Decca 2007, Liu 2019, Bimonte 2021):** First-principles BC specular, BC diffuse (WH), and KF quantum models shift local Drude by only $-0.002\%$ to $-0.354\%$ (strictly away from the data), leaving all three benchmarks excluded ($`0/30, 7\text{--}8/30, 0/40`$ in band; vs. non-passive KM and lossless plasma fitting $`30/30, 30/30, 40/40`$). The **Au–Au Casimir discrepancy remains unexplained**.

## Contents

- `proof.md`: Derivation, Theorems 1–4 & Proposition 5, unconditional vs. sign-conditional separation, two-regime comparison tables, phase-convention hypothesis, finite-disk check, and 19 verified references.
- `verify_all.py`: Deterministic, self-contained 8-suite verification script embedding all 150+60 Dhital et al. points and 100 Au–Au Casimir points (zero warnings under `python3 -W error -B`, runs in `13.82 s`).
- `verification_output.txt`: Verbatim stdout from an independent clean replay of `verify_all.py`.
- `log.md`: Research, derivation, revision, and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted AI solver trajectory.
- `SHA256SUMS`: Integrity checksums for all tracked artifacts.

## Reproducibility

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -B verify_all.py
```

Verify checksums:

```bash
shasum -a 256 -c SHA256SUMS
```
