# PC-004757: Zero-Point and Thermal Contributions to Chemical Free-Energy Shifts Under Collective Strong Coupling

**Claim:** **Model-based partial answer** within equilibrium Pauli–Fierz / Hopfield and local continuum Casimir–Lifshitz point-dipole thermodynamics, establishing the exact zero-temperature, thermal-correction, and electromagnetic-vacuum-fluctuation decomposition of ground-state reaction free-energy shifts at fixed molecular density—from the single-mode Pauli–Fierz benchmark and anharmonic/double-well exact diagonalization to 3D multimode Fabry–Pérot Casimir–Lifshitz–Matsubara cavities—together with parametric confinement thresholds in $`|\Delta_r\alpha_{\mathrm{vib}}(0)|`$ and explicit model-validity boundaries.

### Literature Attribution (Refs. [1] and [3] vs. New Contributions)
- *From Ref. [1] (Sun & Ribeiro 2024):* single-mode thermal reduction relative to $T=0$ and $`O(1/N)`$ fixed-density dilution.
- *From Ref. [3] (Kotov et al., PRL 135, 263601 (2025)):* non-resonant, static-screening-dominated 3D planar Casimir–Lifshitz ground-state shifts negligible in micron cavities.
- *New here:* unified multi-species Matsubara free-energy formulation, exact gauge-invariant classical-EM diagnostic (`M1`/`M2`), **Multimode Thermal Reversal** ($`\tau_L^* = 2.2277\dots`$, $`x_T^*(L_{\mathrm{res}}) \approx 10.0\text{–}12.5`$), and parametric $`|\Delta_r\alpha_{\mathrm{vib}}(0)|`$ thresholds with explicit weak-coupling and continuum validity limits.

## Main Theorems & Results

1. **Theorem 1 (Exact Single-Mode Benchmark & Matsubara Unification):** Proves exact polariton identities yielding $`\Delta\mu_{F,T=0}^{\mathrm{1m}} = \hbar g^2 / \sqrt{(\omega_F+\omega_c)^2+\Omega^2}`$ and exact multi-species Matsubara shift $`\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{1m}}(T) = \frac{k_B T}{V}\sum_{m=1}^\infty \frac{\xi_m^2}{\varepsilon(i\xi_m)\xi_m^2+\omega_c^2}\frac{\Delta_r\alpha_{\mathrm{vib}}(i\xi_m)}{\epsilon_0}`$. Proves via Karamata's majorization inequality that thermal corrections strictly oppose zero-point shifts ($`-\Delta F_{T=0}^{\mathrm{1m}} < \Delta F_{\mathrm{th}}^{\mathrm{1m}}(T) < 0 < \Delta F_{\mathrm{Q}}^{\mathrm{1m}}(T) < \Delta F_{T=0}^{\mathrm{1m}}`$), with resonant single-mode crossover $`x_T^{*(\mathrm{1m})} = 1.63230659\dots`$, evaluated explicitly across all four IR modes of the Sun & Ribeiro $`\mathrm{S_N2}`$ reaction ($`\mathrm{C_2H_5Br + Cl^- \rightleftharpoons C_2H_5Cl + Br^-}`$).
2. **Theorem 2 (Role of Electromagnetic Vacuum Fluctuations & Two-$`\hbar`$ Gauge Diagnostic):** Under the gauge-invariant matched classical-EM treatment **M1** ($`\hbar_{\mathrm{EM}} \to 0`$ at fixed $`\hbar_{\mathrm{mol}}=\hbar`$ in minimal coupling, preserving exact quantum $`\hat H_{\mathrm{mol}}`$ and calibrated cavity response), unitary shift $`\hat U(\mathbf{A}) = \exp(\frac{i}{\hbar}\mathbf{A}\cdot\hat{\boldsymbol{\mu}}_{\mathrm{tot}})`$ proves $`\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{M1,1m}}(T) \equiv 0`$ identically for arbitrary harmonic or anharmonic $`\hat H_{\mathrm{mol}}`$, and projects 3D Fabry–Pérot cavities onto the $m=0$ Matsubara term (identically zero for metallic PEC/Drude mirrors; classical $`O(k_B T/L^3)`$ static image screening for dielectric mirrors). Proves naive dipole-gauge classicalization violates gauge invariance and produces a spurious $T=0$ dipole self-energy artifact exceeding the true quantum shift.
3. **Anharmonic & Double-Well Exact Diagonalization:** Confirms Coulomb–Dipole gauge invariance ($`\le 3.0\times 10^{-13}`$ eigenvalues, $\le 4.3\times 10^{-11}$ free energies), exact $`|\Delta\Delta F_{\mathrm{M1}}| \le 3.9\times 10^{-14}`$, $1/N$ single-mode scaling (ratio `3.0003` for $`N=1,2,3`$), and opposing thermal corrections across strongly anharmonic quartic oscillators and asymmetric double-well isomerization with nonlinear dipole $`\mu(q) = q + 0.05 q^2`$.
4. **Theorems 4–5 (3D Multimode Fabry–Pérot Lifshitz–Matsubara Theory & Multimode Thermal Reversal):** Proves the exact intensive shift $`\Delta\Delta F_{\mathrm{rxn}}^{\mathrm{FP}}(L,T)`$, closed-form PEC kernel, Abel–Plana thermal decomposition (`7.04e-13`), and exact Green-tensor bridge proving metallic $m=0$ cancellation. Discovers **Multimode Thermal Reversal**: the universal retarded PEC crossover $`x_T^{*(\mathrm{FP,ret})} = 8.86072591\dots`$ at $`L_{\mathrm{res}}`$ is **$`5.43\times`$ stricter** than single-mode $1.6323$ (Drude gold: $`x_T^* \approx 10.01\text{–}10.15`$, $`T^* = 83.8\text{ K}`$ for $`\mathrm{S_N2}`$ C–Br, $138.2\text{ K}$ for C–C, $241.0\text{ K}$ for C=O); at $300\text{ K}$ and $`L_{\mathrm{res}} = 8.576\,\mu\text{m}`$, $99.995\%$ of the $`\mathrm{S_N2}`$ ZPF shift is thermally cancelled.
5. **Theorem 6 (Parametric Regime Boundaries in $`|\Delta_r\alpha_{\mathrm{vib}}(0)|`$ & Validity Limits):** Expresses $`g_{1,\min} \propto |\Delta_r\alpha_0|^{-1/2}`$, $`V_{\mathrm{eff},\max} \propto |\Delta_r\alpha_0|`$, and non-retarded $`L_{\max} \propto |\Delta_r\alpha_0|^{1/3}`$ explicitly across $1\text{–}100\,\text{\AA}^3$, and marks formal extrapolations outside the weak-coupling ($`g_1/\omega_v > 0.1`$) and continuum point-dipole ($`L < 5\text{ nm}`$) validity ranges, showing that micron-scale IR Fabry–Pérot cavities at $300\text{ K}$ yield $`|\Delta\Delta F_{\mathrm{Q}}^{\mathrm{FP}}| \sim 10^{-21}\text{–}10^{-15}\text{ kJ/mol}`$ and that reaching $0.01\text{–}0.1\text{ kJ/mol}$ lies at or beyond the boundary of the weak-coupling / continuum point-dipole model.

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof (8 verified opened references).
- [`verify_all.py`](verify_all.py): Independent `SymPy` + `NumPy`/`SciPy` verification suite (`92/92` checks, `-W error`).
- [`verification_output.txt`](verification_output.txt): Verbatim verification output.
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -W error -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
