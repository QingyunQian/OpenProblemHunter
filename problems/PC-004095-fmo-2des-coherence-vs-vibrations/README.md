# PC-004095: Distinguishing Excited-State Coherence from Vibrational Beats in FMO Spectroscopy

**Claim:** **Full solution** establishing exact $\mathrm{SO}(3)$ polarization-tensor extinction and nonadiabatic vibronic GSB leakage (Theorem 1 & Prop. 1.2), an exact KMS / detailed-balance rephasing and non-rephasing beating-map residual that suppresses all ground-state vibrational beats pointwise in static disorder by up to $109{,}934\times$ at $77\text{ K}$ and $4{,}084\times$ at $300\text{ K}$ alongside a strictly GSB-free upper-left ESA window (Theorem 2), the static-disorder ensemble ceiling and exact vibronic $x$ vs. $x^2$ protection law resolving picosecond persistence in FMO at $77\text{ K}$ vs. $300\text{ K}$ (Theorem 3), and a noise-robust statistical discriminator achieving $0/100$ false positives and $0.1\%$ blind 3D-2DES lifetime recovery at both temperatures (Theorem 4).

## Main Theorems & Results

1. **Theorem 1 & Proposition 1.2 (Exact $\mathrm{SO}(3)$ Binet–Cauchy Extinction & Nonadiabatic GSB Leakage):** Proves $W_{\mathrm{CS}}(\boldsymbol{\mu}_a,\boldsymbol{\mu}_b,\boldsymbol{\mu}_c,\boldsymbol{\mu}_d) = \tfrac{1}{12}(\boldsymbol{\mu}_a\times\boldsymbol{\mu}_b)\cdot(\boldsymbol{\mu}_c\times\boldsymbol{\mu}_d)$ under coherence-specific polarization $\mathbf{P}_{\mathrm{CS}} = (\pi/4, -\pi/4, \pi/2, 0)$, extinguishing 100% of population pathways, downhill EET cross-peaks, and adiabatic/monomer GSB beats. Proves why $\mathbf{P}_{\mathrm{CS}}$ alone is insufficient in vibronically mixed FMO (`100/100` false positives under naive $\mathbf{P}_{\mathrm{CS}}$ due to nonadiabatic vibronic dipole mixing).
2. **Theorem 2 (Exact KMS / Detailed-Balance Rephasing & Non-Rephasing GSB Cancellation + Complementary ESA Window):** Introduces $\Delta\mathcal{B}_{\mathrm{R}}^{\mathrm{CS}}(\omega_1,\omega_3;\omega_2\mid t_0) = \mathcal{B}_{\mathrm{R}}^{\mathrm{CS}}(\omega_1,\omega_3;-\omega_2\mid t_0) - e^{-\hbar\omega_2/k_B T}\,\mathcal{B}_{\mathrm{R}}^{\mathrm{CS}}(\omega_1+\omega_2,\omega_3-\omega_2;+\omega_2\mid t_0)$ (and non-rephasing analogue), proving exact cancellation of all ground-state vibrational coherence pointwise in static disorder for arbitrary nonadiabatic vibronic mixing, anharmonicity, and non-Markovian baths. Under realistic finite vibrational dephasing $\delta\gamma = \tfrac{1}{2}\gamma_v$, achieves $109{,}934\times$ total GSB suppression at $77\text{ K}$ (`EXC/GSB = 38,974x`) and $4{,}084\times$ at $300\text{ K}$ (`EXC/GSB = 139.5x`), complemented by a GSB-free two-exciton ESA window (`EXC/GSB = 943.8x` at $77\text{ K}$).
3. **Theorem 3 (Static-Disorder Ceiling, Vibronic $x$ vs. $x^2$ Protection Law, & FMO Persistence Verdict):** Proves purely electronic interexciton coherence never persists to $1\text{ ps}$ in FMO ensembles at $77\text{ K}$ or $300\text{ K}$ ($\tau_{\mathrm{inh}} \in [223, 394]\text{ fs}$, full ensemble lifetimes $75\text{--}214\text{ fs}$ at $77\text{ K}$ and $33\text{--}85\text{ fs}$ at $300\text{ K}$). Proves vibronic mixing weight $x = \sin^2\phi$ gives $\text{CS amplitude}\propto x$ while static-disorder variance and bath pure dephasing scale as $x^2 = \sin^4\phi$. Full TCL2-Strang vibronic 2DES simulations ($N_{\mathrm{dis}} = 50$) establish: **at $77\text{ K}$, vibronic excited-state coherence persists onto the picosecond scale** ($\tau_{\mathrm{exc}}^{\mathrm{ens}} = 1.33\text{ ps}$, late AC-RMS $7.08\%$ Model A / $2.24\%$ Model B at $180\text{ cm}^{-1}$); **at $300\text{ K}$, resonant $180\text{ cm}^{-1}$ vibronic coherence decays in $305\text{ fs}$** ($0.39\%$ / $0.01\%$ late AC-RMS), while only weakly mixed high-frequency modes ($770\text{ cm}^{-1}$) remain disorder-immune at sub-percent amplitude.
4. **Theorem 4 (Statistical Certifiability, Negative Control, Blind Recovery & CRLB):** Bias-Corrected KMS–CS achieves `0/100` false positives on pure leaked nonadiabatic GSB controls at both $77\text{ K}$ and $300\text{ K}$ (vs. `100/100` for naive $\mathbf{P}_{\mathrm{CS}}$), recovers disordered 3D-2DES excited-state lifetimes to `0.1%` (`1325 fs` vs `1326 fs` at $77\text{ K}$; `305 fs` vs `305 fs` at $300\text{ K}$), and sets explicit $5\sigma$ matched-filter SNR thresholds ($\mathrm{SNR}_{\min} = 11.6\text{--}37$ at $77\text{ K}$ vs. $257\text{--}10^4$ at $300\text{ K}$).

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proof and microscopic 2DES analysis (16 verified references).
- [`verify_all.py`](verify_all.py): Independent `SymPy` + `NumPy`/`SciPy` 5-suite verification script (`-W error`).
- [`verification_output.txt`](verification_output.txt): Verbatim verification output.
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -W error -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
