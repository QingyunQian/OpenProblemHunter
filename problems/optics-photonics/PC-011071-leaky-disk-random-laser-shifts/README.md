# PC-011071 — Collective Frequency Shifts in Larger Leaky Disk Random Lasers

## Verdict

**NO.** Within the delocalized, fractional-finesse multimode lasing regime of two-dimensional scalar Steady-State Ab Initio Laser Theory (SALT) for uniformly pumped circular leaky random disks ($R \ll \xi_{\mathrm{loc}}$, $\kappa_m > \delta k$ and $\kappa_m > \gamma_\perp$, multiple steady lasing modes above threshold), the collective frequency shift $|k_\mu^{(c)}|$ does **not** typically exceed the conventional single-resonance pulled detuning $|\Delta k_\mu^{(0)}|$ as the optical size $k_a R$ increases.

This refutes the heuristic large-$k_a R$ conjecture proposed in Türeci, Ge, Rotter, and Stone, *Science* 320, 643 (2008) (`arXiv:0805.4496`) and Türeci et al., *Nonlinearity* 22, C1 (2009) (`arXiv:0811.3542`). Although multi-CF modal hybridization genuinely strengthens with $k_a R$ (dominant CF weight $\xi_{M_\mu}$ drops toward $0.45\text{--}0.60$), the typical shift ratio $\mathcal{R} = \mathrm{med}(|k_\mu^{(c)}| / |\Delta k_\mu^{(0)}|)$ remains strictly below unity ($\approx 0.10\text{--}0.35$, with no upward divergence up to $k_a R = 90$ and $N_{\mathrm{CF}} = 120$ RMT) due to three exact mechanisms established in `proof.md`:

1. **Exact Biorthogonal Frequency-Shift Identity & Ratio Saturation (Theorem 1 & Corollary 1):** Exact non-SVEA SALT yields $\mathcal{R}_\mu \simeq |\sigma_\mu|\, \frac{\kappa_1^\mu/(\gamma_\perp + \kappa_1^\mu)}{|\Delta k_\mu^{(0)}|/\gamma_\perp} + O(\kappa_1^\mu/k_a)$, where $\frac{\kappa_1^\mu}{\gamma_\perp + \kappa_1^\mu} < 1$ saturates uniformly for all $\kappa_1^\mu/\gamma_\perp > 1$ and the finite-size non-SVEA Helmholtz curvature redshift vanishes as $O(1/(k_a R))$.
2. **Gain-Bandwidth Selection Floor on $|\Delta k_\mu^{(0)}|$ (Theorem 2):** Above threshold ($P = D_0/D_{\mathrm{th}}^{(1)} > 1$), active multimode lasing states populate the gain curve across $|\Delta k_\mu^{(0)}|/\gamma_\perp = \Theta(\sqrt{P-1}) \approx 0.15\text{--}0.30$ (and even as $P \to 1^+$ stay $O(\sqrt{\sigma_\kappa/\bar\kappa})$ due to passive decay-rate spread), rather than collapsing with the passive mean spacing $\delta k \propto (k_a R)^{-1}$.
3. **Petermann–Self-Averaging Cancellation & Complex-Symmetric Parseval Constraint on $|\sigma_\mu|$ (Theorem 3):** While the passive Petermann factor diverges linearly in quasi-ballistic disks ($K_m \simeq 0.23\, k_a R$) and scales with the Thouless conductance $K_m \sim k_a \ell_t$ in diffusive disks, 2D spatial self-averaging over $N_{\mathrm{cell}} \sim (k_a R)^2$ speckle cells cancels the $k_a R$ growth of $\sigma_\mu^{\mathrm{diag}}$, multimode spatial hole-burning further smooths intensity contrast as $1/\sqrt{N_{\mathrm{act}}}$, and complex-symmetric biorthogonality constrains the off-diagonal coupling via the exact Parseval identity $\sum_{n\neq 1}(B_{1n}^\mu)^2 = \int_{\mathcal{D}} \varepsilon_c(w - B_{11}^\mu)^2 \varphi_1^2\,d^2x = O(\sigma_w^2)$ with no small-denominator divergence ($|k_\mu - k_n^\mu| \ge \kappa_n^\mu$).

## Files

- [`proof.md`](proof.md) — Complete analytical derivation (Theorems 1–3, Corollary 1, regime boundaries) and full multi-regime 2D SALT numerical evidence (quasi-ballistic $k_a R = 10\text{--}90$, exact Polar FD strong-scattering diffusive $\ell_t/R = 0.84 \to 0.28$, Li Ge Thesis Fig. 7.8 benchmark, high-pump $P \le 6$, $\kappa/\gamma_\perp$ decade sweep, and asymptotic RMT).
- [`salt2d_solver.py`](salt2d_solver.py) — Standalone pure-CPU Python/NumPy/SciPy 2D SALT engine implementing two independent passive CF solvers (`PolarCFEngine` variational FD + Woodbury exact Hankel DtN BC and `BesselCFEngine` continuous uniform-disk Bessel–Hankel Galerkin), exact threshold mode continuation, log-intensity Anderson-DIIS + intensity-parameterized analytical-Jacobian Newton, exact 2D real-space PDE residual audit, and exact $k_\mu$-dependent CF basis re-evaluation.
- [`verify_all.py`](verify_all.py) — Self-contained reproducible verification suite (6 comprehensive checks, runs on standard CPU Python/NumPy/SciPy).
- [`verification_output.txt`](verification_output.txt) — Exact verbatim stdout log from running `python3 -B verify_all.py`.
- [`log.md`](log.md) — Research, solver engineering, and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Full redacted AI session trajectory exported directly from the solver session transcript.
- [`SHA256SUMS`](SHA256SUMS) — SHA-256 checksum manifest for all committed files.

## Reproduction

```bash
cd problems/optics-photonics/PC-011071-leaky-disk-random-laser-shifts
shasum -a 256 -c SHA256SUMS
python3 -B verify_all.py
```

Requires Python 3.10+, `numpy`, and `scipy`.
