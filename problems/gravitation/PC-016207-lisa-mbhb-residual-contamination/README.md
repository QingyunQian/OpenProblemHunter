# Impact of Loud MBHB Waveform Residuals on Other LISA Sources and Contamination-Based Accuracy Requirements (PC-016207)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Problem:** [PC-016207](https://openrsi.foundation/openrsi-physics/#commons/p/PC-016207) (gravitation) · **Result:** Complete analytical contamination theory (Theorems 1–6) and 6-suite 3-channel LISA TDI-1.5 $(A, E, T)$ global-fit verification (including 11D GLASS-style 3-block Gibbs MCMC, trans-dimensional RJMCMC, and 200-trial non-central $\chi^2$ SGWB ensembles) answering all three open questions of arXiv:2311.01300 Sec. 3.2.3.

## Main Results

1. **Exact Global-Fit Projection & Resolution of the Toubiana–Gair Paradox (Theorem 1, Suite 1):**
   - In a simultaneous LISA global fit, the raw MBHB modeling error $\delta h_M$ splits orthogonally with exact Pythagorean conservation $\|\delta h_M\|^2 = \|\Delta\Theta_M^{\mathrm{isol}}\|_{\Gamma_{MM}}^2 + \rho_{\mathrm{res}}^2$. Only the post-fit orthogonal residual $\delta h_\perp = P_{\perp,M}\delta h_M$ (norm $\rho_{\mathrm{res}} = \sqrt{\alpha_\perp}\,\|\delta h_M\|$) propagates into co-fitted sources via the exact Schur-complement bias identity $\Delta\Theta_W^{\mathrm{sys}} = \widetilde{\Gamma}_{WW}^{-1}(\mathbf{J}_W|\delta h_\perp)_{aet}$ (verified to $5.75\times 10^{-13}$; parallel-component leakage $2.43\times 10^{-14}$).
   - **Toubiana–Gair inversion:** Orthogonal waveform errors ($\alpha_\perp \to 1$, such as omitted higher multipoles where $\alpha_\perp = 0.976\text{--}0.979$ for $q=4\text{--}8$) evade single-source MBHB parameter bias precisely by dumping 100% of their norm into global-fit contamination (verified: $3.86\times 10^{-12}\sigma$ MBHB self-bias producing a $12.51\sigma$ bias on a co-fitted weak MBHB).

2. **Three-Order-of-Magnitude Source-Class Vulnerability Hierarchy (Theorems 2–4, Suites 2–5):**
   - **Rank 1 — Coincident faint MBHBs ($|\Delta t_c| \le 300\,\mathrm{s}$):** $\kappa \approx 0.25\text{--}0.35$, admissible $\rho_{\mathrm{res,adm}} \approx \mathbf{2.9\text{--}4.0}$ (1$\sigma$). Full 11D 3-block Gibbs MCMC ($\hat{R}_{\max} \le 1.021$) confirms LSA at $\rho_{\mathrm{res}} = 31.3$ and reveals $+44\text{--}45\%$ nonlinear amplification at $\rho_{\mathrm{res}} = 93.6$ plus catastrophic template capture of a $\rho_2 = 17.5$ binary at $\rho_{\mathrm{res}} = 189.8$.
   - **Rank 2 — Trans-dimensional RJMCMC "ghost" MBHBs:** Missing/inaccurate $(\ell, m)$ higher harmonics mimic a lower-mass $(2,2)$ MBHB with $\mathcal{M}_{c,\mathrm{ghost}} = (2/m)^{8/5}\mathcal{M}_c$, yielding $\kappa_{\mathrm{ghost}}(3,3\to 2,2) = 0.880$ ($\rho_{\mathrm{res,crit}} = \mathbf{10.2}$) and $\kappa_{\mathrm{ghost}}(4,4\to 2,2) = 0.717$ ($\rho_{\mathrm{res,crit}} = \mathbf{12.6}$). Genuine RJMCMC ($N_M = 1 \leftrightarrow 2$) confirms broadband IMR-MR ghost creation at $\rho_{\mathrm{res,crit}} = \mathbf{16.3}$ ($P(N_M=2|d): 0.000 \to 1.000$).
   - **Rank 3 — Hierarchical isotropic & peaked SGWBs in 3-channel $(A,E,T)$ fits:** Because the low-frequency $T$-channel suppresses GW SNR$^2$ by $5.0\times 10^{-7}$ at $1\,\mathrm{mHz}$ and excess residual power is strictly positive-definite, SGWB bias stacks **linearly in $N_M$ and quadratically in $\rho_{\mathrm{res}}$** ($R(50)/R(1) = 50.0000$). For $N_M = 20$ loud $10^6\,M_\odot$ MBHBs at current-model $\rho_{\mathrm{res}} = 45$ (arXiv:2612.13688 median), a null $\Omega_{\mathrm{GW}} = 0$ universe yields $+7.46\sigma$ analytic ($+7.37\sigma$ MCMC; $99.5\%$ empirical $> 5\sigma$ false-positive rate in 200 non-central $\chi^2$ realizations), setting $\rho_{\mathrm{res,adm}} = \mathbf{16.8}$ ($N_M = 20$) and $\mathbf{10.6}$ ($N_M = 50$). A spectral sign crossover at $f_{\mathrm{cross}} \approx 1.8\,\mathrm{mHz}$ routes $10^7\,M_\odot$ residuals into acceleration noise $\eta_{\mathrm{acc}}$ and $2\,\mathrm{mHz}$ spectral bumps ($\xi = +0.156$, $\rho_{\mathrm{res,adm}} = \mathbf{19.0}$).
   - **Ranks 4–8 (Less Vulnerable Classes):** Near-plunge EMRIs ($t_{\mathrm{plunge}} \sim 10\,\mathrm{d}$: $\rho_{\mathrm{res,adm}} \approx \mathbf{60}$), Galactic-binary catalog extreme-value tail ($N_{\mathrm{GB}} = 2000$: $\rho_{\mathrm{res,adm}} \approx \mathbf{140}$), long-lived EMRIs ($\mathbf{260}$), typical single GBs ($\mathbf{890}$), and SOBHBs ($\mathbf{1190}$ for $M_z \le 10^6 M_\odot$; completely decoupled for $M_z = 10^7 M_\odot$).

3. **Contamination-Based Waveform Accuracy Requirements & Mitigation (Theorems 5–6, Suites 5–6):**
   - Preventing ghost MBHBs and hierarchical SGWB bias requires $\rho_{\mathrm{res}} \lesssim \mathbf{10\text{--}16}$ (tightening to $\mathbf{3\text{--}4}$ for coincident mergers) and **zero sky-mode reversals** (a reflected-mode flip at $10^7 M_\odot$ amplifies $\rho_{\mathrm{res}}$ by $14.2\text{--}14.7\times$).
   - Via $\mathcal{M}_{\mathrm{adm}} = \rho_{\mathrm{res,adm}}^2 / (2\alpha_\perp \rho_{\mathrm{MBHB}}^2)$, current FD models (`IMRPhenomXHM`/`SEOBNRv5HM`) are adequate for contamination at $M_z = 10^5 M_\odot$, but **must improve by $10\text{--}100\times$ in mismatch** at $M_z = 10^6\text{--}10^7 M_\odot$ (reaching $\mathcal{M} \lesssim 10^{-5}\text{--}8\times 10^{-5}$ at $\rho \sim 2500\text{--}5000$, and $\mathcal{M} \lesssim 3\times 10^{-6}\text{--}1.5\times 10^{-5}$ at $\rho = 10^4$).
   - Operational backstop: $\pm 6\,\mathrm{hr}$ merger gating around $N_M = 20$ loud $10^6 M_\odot$ mergers costs $0.68\%$ duty cycle and cuts SGWB bias by $143\times$, but cannot suppress long $10^5 M_\odot$ inspiral residuals or protect coincident weak sources.

## Reproduce

Run the deterministic, self-contained 6-suite verification script (`numpy` + `scipy` only):

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
```

## Contents

- [proof.md](proof.md) — Complete analytical derivation (Theorems 1–6), numerical tables, scope caveats, and verified references
- [verify_all.py](verify_all.py) — Deterministic 6-suite LISA 3-channel TDI-1.5 $(a, e, t)$ global-fit verification script
- [verification_output.txt](verification_output.txt) — Exact captured output of `verify_all.py` (`ALL 6 VERIFICATION SUITES PASSED SUCCESSFULLY`)
- [log.md](log.md) — Chronological research, calibration, and numerical diagnostics log
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted session trajectory
- [SHA256SUMS](SHA256SUMS) — SHA-256 integrity manifest for all tracked files
