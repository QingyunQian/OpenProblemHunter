# PC-014096: Stationary Scalar-Field Quasinormal Resonances in a Schwarzschild Unruh State

## Executive Summary & Verdict

We provide a complete analytical and high-precision numerical solution to Physics Commons problem **PC-014096** (*Stationary scalar-field quasinormal resonances in a Schwarzschild Unruh state*) for a massless, minimally coupled real scalar field $\phi$ on the fixed four-dimensional asymptotically flat Schwarzschild exterior ($r > 2M$, $G = c = \hbar = 1$) in the Unruh state $|0_U\rangle$, evaluated across the near-horizon/photon-sphere zone $2M < r, r' < 3M$.

### Main Physical Answer

**No identifiable stationary QNM resonance peaks or spontaneous fluctuation enhancements survive in the raw Hawking-excitation real-frequency spectrum $S^U_\ell(\omega < 0; r, r')$, in the $\ell$-summed local excitation spectrum $S^U(\omega < 0; r, r)$, in the static Unruh–DeWitt (UDW) detector excitation rate $\dot{\mathcal{F}}_U(E > 0; r)$, or in the state-specific time-domain thermal excess $\Delta G^{U-B}_\ell(\tau; r, r)$.** Specifically:

1. **Exact complex-plane pole structure & Matsubara cancellation (Theorems 1–3):**
   - For the Unruh spectrum $S_\ell^U(\omega; r, r') = K_\ell^{\mathrm{up}}(\omega; r, r') + \Theta(\omega) K_\ell^{\mathrm{in}}(\omega; r, r')$ (with $\tau = t - t'$, so $\omega < 0$ is thermal Hawking excitation and $\omega > 0$ is vacuum + thermal de-excitation), **every Matsubara pole** $\omega_k = \pm i k/(4M)$ ($k \in \mathbb{Z}\setminus\{0\}$) of the Bose–Einstein factor $(1 - e^{-8\pi M \omega})^{-1}$ cancels **identically** against simple zeros of $[A_{\mathrm{in},\ell}(\omega) A_{\mathrm{in},\ell}(-\omega)]^{-1}$ in the `up`-sector kernel $K_\ell^{\mathrm{up}}$. By contrast, in the Hartle–Hawking state $S_\ell^H$, Matsubara poles survive on the imaginary-axis branch cut purely from the thermally populated `in` sector.
   - Away from the Price-tail branch cuts along $\pm i[0,\infty)$, the only poles of $K_\ell^{\mathrm{up}}$ are simple QNM poles at $\omega_{n\ell}, -\omega_{n\ell}^*$ (LHP) and $\omega_{n\ell}^*, -\omega_{n\ell}$ (UHP). Their exact residues are determined in closed form via the Berti–Cardoso/Leaver excitation factors $B_{n\ell}$ and cross-checked to $\le 10^{-10}$ against direct 12-point Cauchy contour integration.
   - The thermal-to-vacuum QNM residue ratio is **exact and independent of $(r, r')$**:
     $$\frac{|\operatorname{Res}_{\omega = -\omega_{n\ell}^*} K_\ell^{\mathrm{up}}(\omega; r, r')|}{|\operatorname{Res}_{\omega = +\omega_{n\ell}} K_\ell^{\mathrm{up}}(\omega; r, r')|} = e^{-8\pi M \operatorname{Re}\omega_{n\ell}},$$
     yielding severe Boltzmann suppression even at the least-damped fundamental QNMs: $6.2285\times 10^{-2}$ ($\ell=0$), $6.3474\times 10^{-4}$ ($\ell=1$), $5.2604\times 10^{-6}$ ($\ell=2$), $4.2498\times 10^{-8}$ ($\ell=3$), and $\sim 0.0890 \times (7.932\times 10^{-3})^\ell$ in the eikonal limit. Moreover, the complex Hawking phase factor $e^{-i\beta_H|\operatorname{Im}\omega_{0\ell}|}$ ($\beta_H|\operatorname{Im}\omega_{0\ell}| \approx 139^\circ\text{--}151^\circ$) rotates the negative-frequency Breit–Wigner contribution to negative sign ($2\operatorname{Im}\operatorname{Res}_{-\omega_{0\ell}^*} K_\ell^{\mathrm{up}}/|\operatorname{Im}\omega_{0\ell}| < 0$ across $2.2M \le r \le 3M$), causing destructive/dispersive interference rather than a positive resonance bump.
2. **Radial dependence and resolution of near-horizon residue growth (Theorem 3):**
   - As $r = r' \to 2M^+$, $|\operatorname{Res}_{\omega_{n\ell}} K_\ell^{\mathrm{in}}(\omega; r, r)|$ approaches a finite nonzero constant, whereas $|\operatorname{Res}_{\omega_{n\ell}} K_\ell^{\mathrm{up}}(\omega; r, r)|$ grows as $(r/(2M)-1)^{-4M|\operatorname{Im}\omega_{n\ell}|} = e^{+2|\operatorname{Im}\omega_{n\ell}||r_*|}$. Using an exact global near-horizon scattering decomposition, we prove that this growth is purely the causal round-trip phase factor $e^{-2i\omega r_*}$ evaluated at complex $\omega_{n\ell}$; on the real $\omega$-axis it has unit modulus, and scattering unitarity $|T_\ell(\omega)|^2 + |R_\ell^{\mathrm{up}}(\omega)|^2 = 1$ strictly caps all real-frequency amplitudes (with $|T_\ell(\operatorname{Re}\omega_{0\ell})|^2 \approx 1/2$, a smooth greybody step rather than a transmission resonance peak).
3. **Real-frequency visibility in local correlations and static UDW detectors (Theorems 4–5):**
   - **Zero-frequency IR exactness:** $S_\ell^U(0; r, r') = \frac{1}{\pi M} Q_\ell(r/M-1)Q_\ell(r'/M-1)$ for all $\ell \ge 0$, summing via Parseval's identity to $\dot{\mathcal{F}}_U(0; r) = (2M/r)^2 T_{\mathrm{loc}}(r)/(2\pi)$.
   - **Raw excitation ($\omega < 0$, $E > 0$):** Strictly monotonically decreasing across the entire near zone ($\max \frac{d}{d\omega}\ln S^U(-\omega; r, r) \le -11.37 M < 0$ for all $r \in [2.05M, 2.95M]$), with zero peaks and zero inflection bumps (also under Gaussian finite-resolution smearing). Individual partial waves $S_\ell^U(-\omega; r, r)$ are strictly monotonic for all $\ell \le 5$ at $r \ge 2.20M$ (and $\ell \le 2$ at $r = 2.05M$), while very close to the horizon ($r = 2.05M$, $\ell \ge 3$) only tiny sub-barrier destructive standing-wave nodes ($S < 10^{-8}$) occur and are completely erased in the $\ell$-sum.
   - **De-excitation ($\omega > 0$, $E < 0$):** Broad partial-wave bumps near $\omega \approx \sqrt{V_\ell(r)}$ are $>99.93\%$ ($\ell \ge 1$) and $93.8\%$ ($\ell = 0$) due to the **state-independent** Boulware vacuum local density of states $\rho_\ell(\omega; r, r) = \frac{2}{r^2}\operatorname{Im} g_{R,\ell}(\omega; r, r)$, not Unruh Hawking excitation.
   - **Surviving collective QNM / null-geodesic ripples in normalized observables:** When divided by the local Rindler thermal baseline $S_{\mathrm{Rind}}(\omega; r)$, the $\ell$-summed Unruh ratio $\mathcal{R}_-^U(\omega; r) = S^U(-\omega; r, r)/S_{\mathrm{Rind}}(-\omega; r)$ interpolates between $(2M/r)^2$ ($\omega \to 0$) and the exact black-hole-shadow solid-angle fraction $f_{\mathrm{up}}^{\mathrm{GO}}(r) = \frac{1}{2}[1 + (3M/r - 1)\sqrt{1 + 6M/r}]$ ($\omega \to \infty$), carrying coherent periodic ripples of amplitude $\pm 2.1\%$ ($r=2.05M$) to $\pm 11.6\%$ relative ($\pm 0.060$ around $0.515$ at $r=2.95M$) — roughly half the state-independent density-of-states ripple ($\pm 12.7\%$ at $r=2.95M$). By FFT analysis, the ripple period is $\Delta\omega(r) = 2\pi / T_1(r)$ to $0.01\text{--}0.05\%$, where $T_1(r)$ is the exact coordinate return time of the first closed self-returning photon-sphere null geodesic ($\Delta\varphi = 2\pi$; $T_1(r) \to 6\pi\sqrt{3}M$, $\Delta\omega \to \Omega_{\mathrm{ph}} = (3\sqrt{3}M)^{-1}$ as $r \to 3M^-$) — the Poisson-summed collective imprint of the fundamental eikonal QNM ladder. However, in raw excitation each cycle is attenuated by $e^{-\beta_H \Omega_{\mathrm{ph}}} = 7.93\times 10^{-3}$ (a $126\times$ drop per period).
4. **Time-domain competition & contrast with sonic-horizon analogues (Theorems 6–7):**
   - While state-independent $\operatorname{Im} G_{U,\ell}^+(\tau; r, r) = -\frac{1}{2} G_{R,\ell}(\tau; r, r)$ exhibits clear QNM ringdown (matching the 1-mode pole sum to $< 0.1\%$ at $\tau = 30M$ for $\ell=1,2$), the state-specific Unruh excess $\Delta G_\ell^{U-B}(\tau; r, r) = G_{U,\ell}^+ - G_{B,\ell}^+$ is strictly positive and monotonically decaying for all $\tau > 0$, governed by an exact universal thermal IR power-law tail $\Delta G_\ell^{U-B}(\tau; r, r) \sim \frac{4}{\pi M} Q_\ell(r/M-1)^2/\tau^2$.
   - Four quantitative structural obstructions separate 4D Schwarzschild from the driven-dissipative polariton sonic-horizon analogue (`arXiv:2110.14452`, `arXiv:2511.12339`): (i) absence of an ergoregion or negative-norm resonator (strict scattering unitarity, zero parametric gain), (ii) single repulsive barrier rather than a two-wall cavity (greybody step $|T_\ell|^2 \approx 1/2$ at $\operatorname{Re}\omega_{0\ell}$ and multipole blending $\lambda_{\mathrm{ph}}/\Omega_{\mathrm{ph}} = 1$), (iii) locked thermal mismatch $T_H / \Omega_{\mathrm{ph}} = 3\sqrt{3}/(8\pi) \approx 0.207 \ll 1$, and (iv) strictly one-way horizon with dominant $\omega = 0$ IR peak.

---

## Contents

| File | Description |
|---|---|
| `proof.md` | Complete self-contained analytical derivations (Theorems 1–7), exact formulas, quantitative tables, and physical synthesis |
| `verify_all.py` | Self-contained reproducible Python (`mpmath` + `numpy`/`scipy`) verification suite implementing all 6 independent numerical checks |
| `verification_output.txt` | Exact verbatim output from running `verify_all.py` (all 6 checks passed) |
| `log.md` | Chronological research, derivation, bug-catch, and verification log |
| `trace/session_trajectory_redacted.jsonl` | Redacted session trajectory |
| `SHA256SUMS` | SHA-256 checksums for all tracked files in this directory |

## Reproduction

```bash
python3 verify_all.py
```

Requires Python 3.10+ with `numpy`, `scipy`, and `mpmath`. Typical runtime: ~28 s on a multi-core CPU (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`).
