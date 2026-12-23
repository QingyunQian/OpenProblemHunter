# PC-003985 — Quantitative Theory and Phase Diagnostics of Strongly Dipolar NaCs Droplets

This directory contains a complete microscopic many-body solution, zero-free-parameter 3D multichannel anisotropic LOCV equation of state, assumption-free 3D nonlocal DFT confirmation of positive/negative-ellipticity asymmetry, and calibrated liquid-vs-crystal phase-diagnostic protocols for Physics Commons problem **PC-003985**.

## Summary of Results

1. **Exact Double-Microwave-Shielding (DMS) Potential & Coupled-Channel Scattering:** Reproduces Zhang et al. (*Nature* **651**, 601, 2026) compensation parameters ($`a_{\mathrm{d0}} = -353.3\,a_0`$, $`a_{\mathrm{d2}}/\sin(2\xi) = 53{,}031.7\,a_0`$), multichannel Johnson log-derivative $`a_s(\xi)`$ across sign reversal ($`|\xi| \approx 5.2^\circ`$) and resonance ($`\sim 9.6^\circ`$), exact microscopic parity $`a_s(-\xi) = a_s(+\xi)`$ to machine precision, and the catastrophic breakdown of mean-field eGPE/LHY for $`|\xi| \ge 5.2^\circ`$.
2. **Zero-Free-Parameter 3D Multichannel Anisotropic LOCV Equation of State:** Solves the 3D coupled-channel pair-correlation Schrödinger equation up to $`l_{\max} = 4`$ (9 even channels), smoothly crossing $`a_s = 0`$ into $`a_s < 0`$, quantitatively reproducing ab-initio PIGS ground-state energies of Melero et al. (`arXiv:2607.06130`), and matching the experimental $\xi = -7.1^\circ$ droplet density with zero fitted parameters ($`n_{\mathrm{eq}} = 1.24\times 10^{14}\,\mathrm{cm}^{-3}`$, $`r_s = 3{,}792\,a_0`$ vs. measured $1.6\times 10^{14}\,\mathrm{cm}^{-3}$, $`r_s = 3{,}600(900)\,a_0`$).
3. **Resolution of Positive- vs. Negative-Ellipticity Discrepancies & Shape Reconciliation:** Even for parity-symmetric $`V_{\mathrm{DMS}}`$, the anisotropic optical trap ($`\{\omega_x, \omega_y, \omega_z\} = 2\pi\times\{15, 27, 53\}\,\mathrm{Hz}`$) pre-elongates the $\xi = 0^\circ$ BEC along $x$ ($`f_2 = -0.154 < 0`$): negative $\xi$ slides barrier-free into a single dense droplet ($`M=1`$), whereas positive $\xi$ encounters a global shape-inversion barrier and an $M=3$ array ground-state window ($`\xi \in [+3.0^\circ, +4.2^\circ]`$), confirmed by assumption-free 3D zero-padded nonlocal DFT (`peaks=(1,1)`, $\langle n\rangle = 8.26\times 10^{12}\,\mathrm{cm}^{-3}$ at $-4.2^\circ$ vs. `peaks=(3,1)`, $1.51\times 10^{12}\,\mathrm{cm}^{-3}$ at $+4.2^\circ$ — a $5.5\times$ asymmetry). Convolving true droplet widths at $\xi = -5.8^\circ$ ($`\sigma_x/\sigma_y = 21.3`$) with the $3.8\,\mu\mathrm{m}$ imaging PSF yields apparent ratio $1.38$, reconciling Zhang et al. Extended Data Fig. 2a.
4. **Liquid vs. Crystal Verdict & Calibrated Experimental Phase Diagnostics:** A 2D Brillouin-zone harmonic-phonon Lindemann criterion calibrated to Ciardi et al. (*PRL* **135**, 153401, 2025; $`\gamma_L^{\mathrm{crit}} = 0.2351`$) proves the experimentally realized NaCs droplets are an **anisotropic strongly correlated superfluid quantum liquid** ($`\gamma_L = 0.3210`$ at $-7.1^\circ$, $0.2972$ at $`-9.0^\circ`$), while lowering $`\Omega_\pi \le 4.5\,\mathrm{MHz}`$ at $\xi=0^\circ$ tunes directly into a 2D triangular monolayer crystal ($`\gamma_L = 0.230 \to 0.206`$, Debye–Waller factor $`0.248\text{--}0.327`$). Three actionable diagnostic protocols are calibrated for $\xi = -7.1^\circ$: (i) $1064\,\mathrm{nm}$ anisotropic Bragg spectroscopy ($`+32.8\%`$ low-$`q`$ anisotropy $`S(0,q_z)/S(q_x,0) = 1.328`$, liquid $`S_{\max} = 1.171 \ll 2.85`$, $`c_T = 0`$); (ii) in-plane $xz$ dipole-locked scissors-mode superfluidity test ($`146.0\,\mathrm{Hz}`$ superfluid vs. $95.1\,\mathrm{Hz}$ rigid crystal, $-34.9\%$ shift); and (iii) quadrupole and $`50\times`$-stiffened transverse breathing-mode spectroscopy ($`f_B: 94.3\,\mathrm{Hz} \to 4.60\,\mathrm{kHz}`$).

## Contents

- `proof.md`: Complete microscopic derivation, LOCV EOS & 3D DFT analysis, positive/negative-ellipticity reconciliation, liquid-vs-crystal Lindemann analysis, 3 diagnostic protocols, and 21 verified references.
- `verify_all.py`: Deterministic, self-contained, warning-free Python verification suite (Sections `[1]`–`[6]`, zero warnings under `python3 -W error -B`).
- `verification_output.txt`: Verbatim stdout from an independent clean replay of `verify_all.py`.
- `log.md`: Research, derivation, and verification log.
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
