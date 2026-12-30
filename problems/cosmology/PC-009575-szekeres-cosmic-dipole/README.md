# PC-009575: Can a quasi-spherical Szekeres model explain the excess cosmic dipole?

## Verdict

**Conditionally YES — with explicit structural requirements and sharp cosmological caveats.**

Using exact 4D general-relativistic null-geodesic and Jacobi/Sachs optical-scalar ray tracing in general quasi-spherical $\Lambda$-Szekeres spacetimes (including Ricci focusing, Petrov-D electric Weyl shear $\Psi_2$, observer Lorentz boosts, exact survey masks, and nonlinear ray-traced kinetic Sunyaev–Zel'dovich scattering), we resolve PC-009575 across six major cosmological probes (**CatWISE2020** quasars, **NVSS**, **RACS-low3**, **LoTSS-DR2**, **Planck 2018 CMB** $T_{\ell=1,2,3}$ + CMB aberration + **SPT kSZ**, and **Pantheon+ SNe Ia** + **DESI/BOSS BAO**):

1. **No-Homogeneous-Dipole Obstruction (Theorem 1):** A shell-density dipole in a quasi-spherical $\Lambda$-Szekeres metric vanishes identically unless accompanied by a Gpc-scale radial monopole inhomogeneity ($\kappa(r) \neq 0$ or $t_B(r) \neq 0$). In the homogeneous limit $\kappa = t_B = 0$, arbitrary $S'(r), P'(r), Q'(r) \neq 0$ are pure gauge and globally isometric to flat $\Lambda$CDM (verified to $< 10^{-6}$). We also prove $E'/E = -\mathcal{A}(r)\cos\gamma$ is strictly pure $\ell=1$ (correcting an $A_0 = -S'/S$ monopole/quadrupole typo in Célérier 2026, `arXiv:2609.01154`, eqs. 33–34).
2. **CMB-Aberration Sign Obstruction for Single-Scale Models & Benchmark Audit (Theorem 2):** In any uncompensated single-scale void/overdensity (whether off-center spherical LTB or minimal 1-scale centered Szekeres), amplifying the $z \sim 1$ source-count dipole induces an anti-aligned CMB lensing convergence dipole $\delta d_A(z_*)/d_A$ that pulls the effective CMB aberration velocity down to $62\text{--}77\,\mathrm{km\,s^{-1}}$ ($> 2.2\sigma$ tension with Planck's $384 \pm 139\,\mathrm{km\,s^{-1}}$). Exact 4D ray tracing also shows that the spherical LTB benchmark of Cai, Ding & Wang (2025, `arXiv:2211.06857`) double-counted the void-pull Doppler term $v_H/c$, overestimating $T_{\mathrm{dip}}$ by nearly a factor of two ($6.40\times 10^{-4}$ exact GR vs $1.23\times 10^{-3}$ claimed).
3. **Decaying-Mode kSZ Catastrophe & Compensated Multi-Scale Resolution (Theorem 3):** Even a tiny inhomogeneous big-bang time $|t_B(0)| = 4.8\times 10^{-5}\,H_0^{-1} \approx 0.7\,\mathrm{Myr}$ explodes the exact nonlinear ray-traced kSZ power to $D_{3000}^{\mathrm{kSZ}} = 7.77\times 10^4\,\mu\mathrm{K}^2$ ($> 26{,}000\times$ SPT's $2.9\pm 1.3\,\mu\mathrm{K}^2$ bound), enforcing pure growing-mode $t_B'(r) \approx 0$. In contrast, physically admissible **compensated two-scale and multi-shell pure-growing-mode $\Lambda$-Szekeres models** (shell-crossing-free from $t_{\mathrm{ls}}$ through $t_0$ to $1.5\,t_0$) drop the 10-observable joint $\chi^2$ from **`56.39` (kinematic $\Lambda$CDM)** to **`8.27`** (deep centered Model S1, $r_{\mathrm{obs}}=0$, $|\delta_0|=3.0\%$), **`4.68`** (intermediate centered Model S2, $r_{\mathrm{obs}}=0$, $|\delta_0|=8.7\%$), and **`1.91`** (multi-shell off-center Model S3, $r_{\mathrm{obs}}=664\,\mathrm{Mpc}$, $|\delta_0|=11.2\%$, matching all CMB, aberration, kSZ, BAO, SNe Ia, quasar, and radio observables simultaneously).
4. **3D Directional Recovery, Systematics, Primordial Rarity, & Falsifiable Predictions (Theorem 4):** Full 240-ray 3D ray tracing with a misaligned observer velocity ($v_{\mathrm{obs}} = 204.5\,\mathrm{km\,s^{-1}}$) locks Planck CMB to $0.0^\circ$ while matching CatWISE2020, NVSS, and RACS-low3 under exact survey masks (mask coupling $< 0.5\%$, $< 1.7^\circ$). However, every viable model requires a Gpc-scale radial monopole contrast $|\delta_0| = 0.03\text{--}0.11$ — a **$20\sigma\text{--}270\sigma$ excursion** relative to standard Gaussian $\Lambda$CDM — and predicts a sharp, falsifiable non-monotonic redshift-tomography signature $\mathcal{D}(z)$ for SPHEREx, Euclid, and SKA.

## Repository Contents

- [`proof.md`](proof.md) — Complete analytical derivations (Theorems 1–4), verified observational summary tables, 6-class model comparison, 3D masked-sky results, systematic robustness audit, and falsifiable tomographic predictions.
- [`szekeres_dipole.cpp`](szekeres_dipole.cpp) — Self-contained C++17 + OpenMP exact 4D $\Lambda$-Szekeres null-geodesic and Jacobi optical-scalar ray tracer.
- [`verify_all.py`](verify_all.py) — Automated Python 3 stdlib verification wrapper compiling and executing `szekeres_dipole.cpp` and asserting all mathematical, curvature, and observational checks.
- [`verification_output.txt`](verification_output.txt) — Exact saved output of `python3 -B verify_all.py` (`ALL CHECKS PASSED`).
- [`log.md`](log.md) — Research methodology, literature verification, numerical diagnostics, and error-resolution log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Complete redacted AI session trajectory.
- [`SHA256SUMS`](SHA256SUMS) — SHA-256 integrity manifest for all files in this directory.

## How to Verify

```bash
shasum -a 256 -c SHA256SUMS
python3 -B verify_all.py
```

Requires `g++` (C++17, optionally with OpenMP `-fopenmp`) and Python 3.10+ (standard library only).
