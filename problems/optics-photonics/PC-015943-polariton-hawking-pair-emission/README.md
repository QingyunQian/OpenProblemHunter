# PC-015943 · Hawking-Like Pair Emission With and Without Horizon Formation in Time-Dependent Polariton Flows

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-015943) · Full analytical and numerical solution

## Summary

We solve both parts of `PC-015943`, originating from the Discussion of Falque *et al.* ([arXiv:2311.01392](https://arxiv.org/abs/2311.01392), Phys. Rev. Lett. **135**, 023401 (2025)), for a coherently driven, lossy one-dimensional exciton-polariton fluid with tunable detuning mass gap $\alpha = m_{\mathrm{det}}/m^* = \sqrt{1 - (gn/\rho)^2}$, supercritical Mach threshold $M_c = \sqrt{1 + \alpha}$ ($M_c = 1.34$ at $\alpha = 0.7956$), Bogoliubov dispersion, and radiative cavity loss $\gamma$.

### Main Results

1. **Exact Massive-Dispersive Criticality, Supercritical Surface Gravity, and Open-System Noise Shield (Theorem 1):**
   - Supercriticality occurs at finite wavenumber $q_c = \sqrt{2\alpha}/\xi_B$ ($1.2614/\xi_B$ at $M_c = 1.34$) with positive superluminal curvature $\Omega''(q_c) = c_B\xi_B\sqrt{2\alpha}/M_c$.
   - Gapped upstream flows exhibit a **two-stage Hawking threshold**: intradownstream $(d_1, d_2)$ negative-norm pair creation opens at $M_c$, whereas escaping cross-horizon Hawking radiation opens only at $M_c^{\mathrm{pair}} > M_c$ ($1.80093$ vs. $1.34000$ at $\alpha = 0.7956, M_L = 0.5$).
   - Exact smooth-waterfall $S$-matrix scattering (pseudo-unitarity $\le 9.8 \times 10^{-11}$) proves that the exponential Hawking slope tracks the **supercritical-point surface gravity** $\kappa_{M_c} = (dv/dx)|_{v = M_c c_B}$ rather than the hydrodynamic $M = 1$ gradient $\kappa_1$.
   - Under bare-polariton Lindblad loss $\gamma > 0$ with exact zero-temperature vacuum noise, the homogeneous steady state has an exact **$\gamma$-independent** Bogoliubov background $N_q^{\mathrm{Bog,ss}} \equiv v_q^2$, bounded uniformly for $\alpha > 0$ by $N_{\max}^{\mathrm{Bog}} = (1-\alpha)/(2\alpha)$ ($0.1285$ at $M_c = 1.34$, vs. infrared divergence as $\alpha \to 0$).

2. **Resolution of Part (i) — Horizonless ECO Thermality and Closeness Criterion $\delta M_{\mathrm{crit}}$ (Theorem 2):**
   - The infrared-to-ultraviolet scale ratio is $q_{\mathrm{mass}}/q_{\mathrm{UV}} = \alpha = M_c^2 - 1$.
   - **Weak mass gap ($\alpha \ll 1$, e.g., $\alpha = 0.10, M_c = 1.049$):** Horizonless subcritical ramps (Protocol 2a) emit a **genuinely quasi-Planckian transient burst** ($R^2_{\mathrm{Pl}} = 0.955\text{--}0.974$) controlled by the quasi-local ramp/peeling rate ($T_{\mathrm{eff}}$ drops from $0.194$ to $0.087$ as $\tau_r$ rises from $0.5$ to $8.0$). Bogoliubov dispersion removes the need for exponentially fine-tuned closeness: flux and thermality saturate once $\delta M \lesssim \delta M_{\mathrm{crit}} \approx 0.02\text{--}0.05$.
   - **Strong `arXiv:2311.01392` mass gap ($\alpha = 0.7956, M_c = 1.340$):** Because $q_c > q_{\mathrm{UV}}$, the relativistic peeling window closes; horizonless ramps emit only weak, broadband, non-thermal dynamical-Casimir pairs ($24\times$ lower flux, $>2{,}300\times$ lower late-time $\Delta_{\mathrm{CS}}$, $T_{\mathrm{eff}} = 2.26\text{--}2.91 > 7\times T_{\mathrm{P1}}$, $R^2_{\mathrm{Pl}} = 0.26\text{--}0.63$), insensitive to $\delta M$ down to $10^{-3}$.
   - **Breakdown of eternal asymptotically critical ECO radiation (Protocol 2b):** Even for Barceló *et al.*'s exponential approach $M_R(t) = M_c - (M_c - M_L)e^{-t/\tau_r}$, superluminal dispersion prevents indefinite trapping, so emission and entanglement always decay transiently.

3. **Resolution of Part (ii) — Five Horizon vs. Horizonless Discriminators and Mass-Gap Protection Against Cavity Loss (Theorems 3 & 4):**
   - Protocol 1 ($M_{\mathrm{fin}} > M_c$) separates cleanly from Protocols 2a/2b ($M_R < M_c$) via: (1) sustained stationary plateau vs. transient decay ($9.75\times$–$40.6\times$ late-time $E_{\mathcal{N}}$ ratio), (2) $\tau_r$-invariant plateau $T_{\mathrm{eff}}$ vs. $\tau_r$-controlled cooling in Protocol 2a, (3) negative-norm downstream partner momentum lock ($q_R = -1.1$ to $-1.2$) vs. positive-norm recoil ($q_R \approx 0$), (4) intradownstream $(d_1, d_2)$ dominance ($\Phi_P/\Phi_H \sim 10\text{--}650\times$), and (5) exact Peres–Horodecki logarithmic negativity $E_{\mathcal{N}}(t)$ and Cauchy–Schwarz $\Delta_{\mathrm{CS}}(t)$ under cavity loss $\gamma$.
   - **Mass-Gap Protection of Hawking Entanglement:** At finite cavity loss $\gamma/\rho_0 = 0.010\text{--}0.030$, the weakly gapped fluid ($\alpha = 0.10$) undergoes complete entanglement sudden death ($E_{\mathcal{N}} = 0$) despite $3\times$–$11\times$ larger lossless entanglement, whereas the massive `arXiv:2311.01392` horizon ($\alpha = 0.7956$) preserves genuine steady-state CW ($E_{\mathcal{N}} = 0.00707$ at $\gamma = 0.020$) and pulsed ($E_{\mathcal{N}}^{\mathrm{pk}} = 0.01224$ at $\gamma = 0.010$, $0.00335$ at $\gamma = 0.030$) quantum entanglement up to $\gamma_{\mathrm{crit}} \approx 0.035\text{--}0.045\,\rho_0$.
   - At Falque *et al.*'s current finesse-3000 cavity ($\hbar\gamma = 80\,\mu\mathrm{eV}$, $\gamma/\rho_0 = 1.144$), classical cross-horizon $G^{(2)}$ correlations survive with a $2.31\times$ Protocol 1 vs. Protocol 2a contrast, while quantum non-separability via far-field homodyne tomography requires $\gamma/\rho_0 \lesssim 0.035$.

## Protocol 1 vs. Protocol 2 Summary

| Observable | Protocol 1 (Horizon, $M_{\mathrm{fin}} > M_c$) | Protocol 2a/2b (Horizonless ECO, $M_R < M_c$) |
|---|---|---|
| Late-time flux & $E_{\mathcal{N}}(t)$ | Stationary plateau ($\Phi_{\mathrm{stat}}, E_{\mathcal{N}}^{\mathrm{stat}} > 0$) | Strictly transient burst decaying to $0$ |
| Ramp-rate $\tau_r$ dependence | Transient startup only; plateau $T_{\mathrm{eff}}, E_{\mathcal{N}}$ invariant | Monotonic $T_{\mathrm{eff}}(\tau_r)$ cooling & flux scaling |
| Spectral thermality ($\alpha = 0.10$) | Quasi-thermal Hawking ($T_{\mathrm{eff}} \approx 0.15$) | Quasi-Planckian burst ($R^2_{\mathrm{Pl}} = 0.974$, saturates $\delta M \lesssim 0.02$) |
| Spectral thermality ($\alpha = 0.7956$) | Supercritical Hawking ($T_H \simeq \kappa_{M_c}/2\pi$) | Non-thermal broadband DC burst ($24\times$ weaker, $R^2_{\mathrm{Pl}} \le 0.63$) |
| Optimal partner momentum $q_R$ | Negative-norm channel ($q_R \approx -1.1$ to $-1.2$) | Positive-norm recoil ($q_R \approx 0$) |
| Loss resilience ($\gamma/\rho_0 = 0.020$) | Preserved at $\alpha = 0.7956$ ($E_{\mathcal{N}} = 0.00707$) | Sudden death ($E_{\mathcal{N}} = 0$ already at $\gamma = 0.005$) |

## Reproduction

`verify_all.py` is completely self-contained (Python 3 standard library + embedded C++17/OpenMP engine compiled automatically with `g++`):

```bash
OMP_NUM_THREADS=6 python3 verify_all.py
```

It runs six independent verification suites:
1. Exact driven-dissipative dispersion, `arXiv:2311.01392` unit mapping, two-stage thresholds, and open-system Lyapunov steady state (`< 10^{-13}`).
2. Exact 6th-order Richardson-extrapolated RK4 smooth-waterfall $S$-matrix across 7 benchmarks (pseudo-unitarity $\le 9.8 \times 10^{-11}$, vacuum Cauchy–Schwarz identity $\le 3.7 \times 10^{-12}$).
3. Time-dependent Gaussian covariance-matrix invariants ($\nu_{\mathrm{phys}} \ge 0.4999$, causal zero-sponge agreement $2.0 \times 10^{-5}$, late-time sponge invariance $9.6 \times 10^{-4}$, and convergence to Suite 2 stationary $S$-matrix flux within $4.6\%$).
4. Horizonless ECO closeness scans ($\delta M \in [10^{-3}, 0.30]$), mass-gap crossover ($\alpha \in [0.03, 0.7956]$), and Protocol 2b decay verification.
5. Ramp-rate $\tau_r$ sweeps and CW/pulsed cavity-loss sweeps ($\gamma/\rho_0 \in [0, 1.144]$) verifying Mass-Gap Protection and finesse-3000 $G^{(2)}$ contrast.
6. Independent stochastic RK4 Truncated Wigner (TWA) 40,000-trajectory Monte Carlo cross-check of cross-horizon $G^{(2)}$ in lossless and lossy regimes.

## Files

- [`proof.md`](proof.md) — Complete analytical derivations, Theorems 1–4, quantitative tables, experimental readout map, and verified bibliography.
- [`verify_all.py`](verify_all.py) — Self-contained 6-suite verification script (Python 3 stdlib + C++17/OpenMP).
- [`verification_output.txt`](verification_output.txt) — Verbatim stdout from a full passing run of `verify_all.py`.
- [`log.md`](log.md) — Chronological research, bug-discovery, and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Full redacted AI session trajectory.
- [`SHA256SUMS`](SHA256SUMS) — SHA-256 integrity manifest for all files in this directory.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
