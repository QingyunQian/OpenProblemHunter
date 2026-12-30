# PC-015570: Dark-Matter Self-Interaction Test of the Dark Axion–Dark Baryon Model Fitted to Apparent Phantom Crossing

This directory contains a complete analytical and numerical solution to Physics Commons problem **PC-015570**, evaluating the dark-sector fifth-force strength, Compton range, exact nonlinear radial halo screening, velocity-dependent rolling-field drag, dynamical/growth signatures, and observational exclusion across the full cosmological posterior of the dark axion–dark baryon (DADB) model (`arXiv:2607.16191`, `arXiv:2503.16415`).

## Headline Results

| Quantity / Test | Result |
|---|---|
| Exact chiral inflection / peak coupling ($m_u/m_d = 0.8$, $\xi = 80/81$) | $\theta_* = 2\arcsin(\sqrt{9/10}) = 0.795167\pi$; $(\Delta G/G_N)_{\mathrm{peak}} = 0.03404$ ($f = 0.22\,M_{\mathrm{Pl}}$), $1.648\times 10^{-3}$ ($f = M_{\mathrm{Pl}}$) |
| Cosmological posterior (4 independent 160-walker DE-MCMC chains, $N = 7{,}610$, $\hat{R} \le 1.0053$) | Global $\Delta\chi^2 = -14.01$ vs $\Lambda$CDM; bimodal split Mode 1 ($f < 0.42\,M_{\mathrm{Pl}}$, $51.4\%$) & Mode 2 ($f \ge 0.42\,M_{\mathrm{Pl}}$, $48.6\%$) |
| Scalar Compton range $|\lambda_C|$ over full posterior | Median $1{,}881\,\mathrm{Mpc}$ (68% CI $[613, 8{,}128]\,\mathrm{Mpc}$, strict min $252.9\,\mathrm{Mpc} \gg 8\,\mathrm{Mpc}$) |
| Exact nonlinear spherical halo-screening BVP (NFW, Einasto, Burkert; $10^9$–$10^{15}\,M_\odot$) | Strictly unscreened across 100% of posterior ($|\mathcal{S}_{\mathrm{tot}} - 1| \le 2.3\times 10^{-5}$ at best fit; inflection-point anti-screening $\mathcal{S}_{\mathrm{tot}} > 1$ when $|\theta_0 - \pi| > 0.2048\pi$; nonlinear screening requires $f \lesssim 2\times 10^{-4}\,M_{\mathrm{Pl}}$ for MW and $\lesssim 2\times 10^{-3}\,M_{\mathrm{Pl}}$ for clusters) |
| Velocity-dependent rolling-field drag ($\mathbf{a}_{\mathrm{drag}} = -(\dot{A}/A)_0\mathbf{v}_{\mathrm{DM}}$) | Scales linearly in $1/f$; even at $f = 1.00\,M_{\mathrm{Pl}}$ ($\Delta G_0/G_N = 1.395\times 10^{-3}$), gives $|(\Delta G/G_N)_{\mathrm{eff,lin}}| = 1.431\times 10^{-2}$ ($8.4\times$ above conservative warp bound) and $|(\Delta G/G_N)_{\mathrm{eff,8Mpc}}| = 2.832\times 10^{-2}$ |
| Exclusion of full posterior by SDSS warps (`arXiv:2610.24618`) | **$67.83\%$** static conservative ($< 1.7\times 10^{-3}$); **$81.18\%$** static fiducial ($< 7.7\times 10^{-4}$); **$83.29\%$** joint static+velocity conservative |
| Exclusion of strong phantom-crossing fits ($\Delta\chi^2 \le -8.0$, $\Delta\mathrm{AIC} \le -2.0$, $N = 1{,}558$) | **$95.70\%$** static conservative; **$100.00\%$** static fiducial; **$100.00\%$** joint static+velocity conservative |
| Best fit inside joint static+velocity surviving region ($16.71\%$ hilltop-frozen corner) | $\Delta\chi^2 = -5.54$, $\Delta\mathrm{AIC} = +0.46 > 0$ (no longer improves over $\Lambda$CDM) |
| Stage-IV discoverability (Rubin LSST + Euclid warps, $\Delta G/G_N \sim 3\times 10^{-4}$) | **$85.40\%$** of full posterior; **$100.00\%$** of strong phantom-crossing subset |

## Files

- `proof.md` — Full mathematical derivations, physical analysis, and quantitative tables for Theorems 1–4.
- `verify_all.py` — Self-contained Python 3 (stdlib + NumPy + SciPy) verification suite reproducing all analytical identities, exact nonlinear spherical halo BVPs, Eisenstein–Hu warp projections, linear growth / Sapone–Arratia checks, and 6-core parallel Differential-Evolution MCMC posterior inference.
- `verification_output.txt` — Exact stdout log from executing `verify_all.py` (`ALL ASSERTIONS PASSED`, 207.9 s runtime).
- `log.md` — Chronological research, modeling, and debugging log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported directly from the solver transcript.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## Reproduction

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
```
