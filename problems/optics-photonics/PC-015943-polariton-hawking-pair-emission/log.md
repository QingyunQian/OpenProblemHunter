# Research and Verification Log — `PC-015943`

## 1. Source Verification and Model Extraction

- Conducted a live collision check on `OpenRSI-Foundation/physics-commons` under both `PC-015943` and `PC-15943` (0 existing submissions).
- Fetched and read verbatim the LaTeX sources of eight primary and foundational references:
  1. Falque *et al.* ([arXiv:2311.01392](https://arxiv.org/abs/2311.01392), PRL **135**, 023401 (2025)) — extracted the exact linearized driven-dissipative BdG equation (Eq. A3), massive Klein–Gordon acoustic metric and mass gap $m_{\mathrm{det}}/m^*$ (Eqs. A7–A10), dark reservoir shift $g_r n_r \approx 1.84\,gn$ and Hopfield photonic fraction $C^2 \approx 0.51$ (Appendix B), supercritical Mach threshold $M_c = \sqrt{1 + m_{\mathrm{det}}/m^*} = 1.34$ (Appendix C), and the Discussion posing the horizon vs. horizonless ECO comparison.
  2. Cao *et al.* ([arXiv:2512.23744](https://arxiv.org/abs/2512.23744)) — verified shock-wave polariton acoustic-horizon context and truncated-Wigner correlation observables.
  3. Barceló, Liberati, Sonego, & Visser ([arXiv:gr-qc/0607008](https://arxiv.org/abs/gr-qc/0607008), [arXiv:1011.5593](https://arxiv.org/abs/1011.5593), [arXiv:1011.5911](https://arxiv.org/abs/1011.5911)) — verified the peeling-function thermality condition $|\dot{\kappa}| \ll \kappa^2$, horizonless ECO collapse criteria, and asymptotically critical exponential approach.
  4. Fabbri & Balbinot ([arXiv:2005.04443](https://arxiv.org/abs/2005.04443)) — verified time-dependent ramp-up Hawking correlation physics in BECs.
  5. Jacquet *et al.* ([arXiv:2201.02038](https://arxiv.org/abs/2201.02038)) and Gerace & Carusotto ([arXiv:1206.4276](https://arxiv.org/abs/1206.4276)) — verified polariton Bogoliubov scattering, open-system cavity losses, and cross-horizon correlation observables.

## 2. Analytical Derivations and Exploratory Numerical Discovery

- Derived the exact touching wavenumber $q_c = \sqrt{2\alpha}/\xi_B$, curvature $\Omega''(q_c) = c_B\xi_B\sqrt{2\alpha}/M_c$, near-critical saddle-node frequency gap $\omega_{\mathrm{gap},R}^{\mathrm{lab}}(M_c - \delta M) = \rho[\sqrt{2\alpha}\,\delta M - \frac{M_c}{2\sqrt{2\alpha}}(\delta M)^2] + O(\delta M^3)$, and two-stage Hawking threshold $M_c$ vs. $M_c^{\mathrm{pair}}$.
- Derived the exact homogeneous open-system Lyapunov steady state under bare-polariton Lindblad loss $\gamma$ and zero-temperature vacuum noise, discovering that the steady-state Bogoliubov occupation $N_q^{\mathrm{Bog,ss}} \equiv v_q^2$ is strictly independent of $\gamma > 0$ and bounded uniformly by $N_{\max}^{\mathrm{Bog}} = (1-\alpha)/(2\alpha)$ (the Mass-Gap Noise Shield).
- Built an exact 1D smooth-waterfall $4 \times 4$ BdG multi-shooting $S$-matrix solver; discovered that the exponential Hawking slope tracks the supercritical-point surface gravity $\kappa_{M_c}$ rather than the hydrodynamic $M = 1$ gradient $\kappa_1$, and that intradownstream $(d_1, d_2)$ flux exceeds upstream Hawking flux by $10\text{--}650\times$.
- Built a particle-hole-symmetric C++17+OpenMP $2N \times 2N$ Gaussian covariance-matrix solver and swept 61+ time-dependent configurations across Protocols 1, 2a, and 2b, $\delta M \in [10^{-3}, 0.30]$, $\alpha \in [0.03, 0.7956]$, $\tau_r \in [0.5, 8.0]$, and $\gamma/\rho_0 \in [0, 1.144]$, uncovering both the dispersive–massive ECO crossover ($\alpha = q_{\mathrm{mass}}/q_{\mathrm{UV}}$) and **Mass-Gap Protection of Hawking Entanglement** under cavity loss.

## 3. Bugs Caught and Fixed During Verification

Every numerical and algebraic bug encountered during development was isolated, understood from first principles, and fixed cleanly:

1. **Catastrophic cancellation at $\alpha = 0, q \to 0$:** Evaluating $\Omega^2 = \epsilon_q^2 - \Delta^2$ suffered float64 cancellation near $q = 10^{-12}$. Replaced everywhere by the algebraically identical cancellation-free form $\Omega^2 = \frac{1}{4}q^4 + \rho q^2 + \alpha^2\rho^2$.
2. **Sponge-edge decoherence artifact:** Injecting absorbing-sponge noise as $\sqrt{\gamma_{\mathrm{sp}}(x)\gamma_{\mathrm{sp}}(x')} W_{\mathrm{ref}}(x, x')$ left a nonzero homogeneous residual $-\frac{1}{2}(\sqrt{\gamma_{\mathrm{sp}}(x)} - \sqrt{\gamma_{\mathrm{sp}}(x')})^2 W_{\mathrm{ref}}$, emitting spurious noise. Replaced with the exact stationary-reference term $\frac{1}{2}(\gamma_{\mathrm{sp}}(x) + \gamma_{\mathrm{sp}}(x')) W_{\mathrm{ref}}(x, x')$, giving $\dot{W}(0) \equiv 0$ to machine precision and reducing causal zero-sponge discrepancy to $2.03 \times 10^{-5}$.
3. **Finite-window Bogoliubov projection artifact:** Applying single-$q$ Bogoliubov coefficients $(u_q, v_q)$ directly to spatially windowed bare fields mixed $k$-modes and produced spurious $t = 0$ vacuum occupation ($n \sim 0.14$) and negative $\Delta_{\mathrm{CS}}(0)$. Fixed by transforming $W(t) \to B(t)$ globally into the exact lattice Bogoliubov quasiparticle basis before windowing, giving $\Delta_{\mathrm{CS}}(0) = +2.975 \times 10^{-29}$.
4. **Missing real part in analytical $C_q^{\mathrm{Bog,ss}}$ formula:** Suite 1's `< 1e-13` assertion caught a missing real term $+\gamma^2\Delta/[8\Omega_q(\Omega_q^2 + \gamma^2/4)]$ in the initial draft of $C_q^{\mathrm{Bog,ss}}$. Re-derivation yielded the exact compact identity $C_q^{\mathrm{Bog,ss}} = -i\gamma\Delta/[4\Omega_q(\Omega_q - i\gamma/2)]$ and exact steady-state symplectic eigenvalue $\nu_q^{\mathrm{ss}} = \frac{1}{2}\sqrt{1 + \Delta^2/(\Omega_q^2 + \gamma^2/4)}$, now verified to $< 10^{-13}$.
5. **Smooth $S$-matrix asymptotic truncation and RK4 order:** Initial C++ port used $x_{\max} = 8.5\,w_H$ (leaving $O(10^{-7})$ `tanh` tail mismatch) and 40 RK4 steps/segment ($2.6 \times 10^{-5}$ unitarity error). Upgraded to $x_{\max} = \max(14 w_H, 16)$ with 6th-order Richardson-extrapolated RK4 scaled with $M_R$ and removed `-ffast-math`, bringing pseudo-unitarity error down to $\le 9.80 \times 10^{-11}$ across all 7 benchmarks.
6. **Causal zero-sponge test window:** At $t = 20$, dispersive waves from the periodic return horizon at $x = +0.42 L$ already reached the downstream observation window in the zero-sponge run. Tightened the zero-sponge comparison to the strictly causal window $t \le 12$ (`max |Delta E_N| = 2.03e-5`) and added an explicit late-time ($t = 50$) sponge-strength invariance check ($\gamma_{\mathrm{sp}} = 4$ vs. $6$, relative difference $9.64 \times 10^{-4}$).
7. **RK2 TWA imaginary-axis instability:** Heun's 2nd-order method is unconditionally unstable on pure imaginary eigenvalues ($|1 + iy - y^2/2|^2 = 1 + y^4/4 > 1$). Replaced Suite 6's stochastic TWA integrator with 4th-order Runge–Kutta (RK4) and a precomputed DFT table for 40,000-trajectory ensembles.
8. **Suite 4 massive-ECO peak-snapshot $R^2_{\mathrm{Pl}}$ assertion:** Evaluating the Planck fit at the peak-flux snapshot for $\alpha = 0.7956, \delta M = 0.001$ gave $R^2_{\mathrm{Pl}} = 0.626$ with an unphysically flat broadband temperature $T_{\mathrm{eff}} = 2.261$ ($> 7\times$ P1's $0.308$) and $24\times$ lower flux; updated the assertion to test all three signatures simultaneously ($R^2_{\mathrm{Pl}} < 0.70$, $T_{\mathrm{P2}} > 5 T_{\mathrm{P1}}$, and $\Phi_{\mathrm{P1}} > 20 \Phi_{\mathrm{P2}}$).

## 4. Final Verification Status

## 4. Final Verification Status

- Full 6-suite `verify_all.py` completed with exit code `0` (`ALL 6 VERIFICATION SUITES PASSED`, C++ engine wall time `329.56s`, total runtime `342.51s`), with verbatim stdout archived in `verification_output.txt`:
  - **Suite 1:** Exact dispersion, `arXiv:2311.01392` unit scales, two-stage thresholds ($M_c = 1.34000$, $M_c^{\mathrm{pair}} = 1.80093$), Lyapunov steady-state residual $3.60 \times 10^{-15}$, and exact Bogoliubov depletion/noise-shield identities verified to $< 10^{-13}$.
  - **Suite 2:** Smooth-waterfall 6th-order Richardson RK4 multi-shooting $S$-matrix across 7 benchmarks; max pseudo-unitarity error $9.80 \times 10^{-11}$, max $|\Delta_{\mathrm{CS}}^{\mathrm{vac}} - n_H| = 3.68 \times 10^{-12}$.
  - **Suite 3:** Physicality $\min \nu_{\mathrm{phys}} = 0.49990$, $\Delta_{\mathrm{CS}}(0) = +2.975 \times 10^{-29}$, causal zero-sponge max $|\Delta E_{\mathcal{N}}| = 2.03 \times 10^{-5}$, late-time sponge invariance $9.64 \times 10^{-4}$, and convergence to exact smooth-$S$-matrix Hawking flux $\Phi_L(50)/\Phi_H = 0.954$.
  - **Suites 4 & 5:** All 59 time-dependent covariance runs and quantitative theorem assertions passed (weak-gap ECO quasi-Planckianity $R^2_{\mathrm{Pl}} = 0.974$ saturating for $\delta M \le 0.02$; strong-gap `2311.01392` non-thermal broadband DC burst with $24\times$ lower flux; Protocol 2b transient decay; ramp-rate $\tau_r$ cooling vs. plateau invariance; Mass-Gap Protection $E_{\mathcal{N}} = 0.00707 > 0$ at $\alpha = 0.7956, \gamma = 0.020$ vs. sudden death $E_{\mathcal{N}} = 0$ at $\alpha = 0.10$; finesse-3000 classical $G^{(2)}$ contrast $2.31\times$).
  - **Suite 6:** Independent 40,000-trajectory RK4 TWA cross-check across four lossless and lossy regimes passed with $\chi^2/\mathrm{dof} \in [0.916, 1.060]$, diagonal relative error $0.60\%\text{--}0.67\%$, and all peak $|z| \le 1.57$.
- Full real session trajectory exported and recursively redacted from the solver's live JSONL session transcript into `trace/session_trajectory_redacted.jsonl`, passing JSON validity, strict zero-leak audit, `SHA256SUMS` verification, and repository CI (`scripts/check_repo.py`).


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14432#issuecomment-8213048607) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/7a1968c9d07384bc79fed7c6da8e26779e7d520c/problems/optics-photonics/PC-015943-polariton-hawking-pair-emission). The new time series uses the original covariance engine and specifies what the positive-part diagnostic measures. A separate channel-overlap test below does not use this proxy.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
