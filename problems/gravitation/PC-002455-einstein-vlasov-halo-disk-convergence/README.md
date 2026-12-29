# Effect of a Collisionless Halo on Convergence of the Stationary Einstein–Vlasov Disk Iteration

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

**Problem**: PC-002455 (`PC-2455`) · Full solution (gravitation / Einstein equations with matter)

## Summary

We resolve PC-002455 affirmatively under the exact stationary axisymmetric, mass-normalized Einstein–Vlasov fixed-point iteration of Ames, Andréasson, and Logg (CQG 33, 155008, 2016; CQG 41, 073001, 2024; GECo):

- **Convergence extension**: Adding an iteratively stable collisionless halo $\lambda \Phi_{\mathrm{halo}}(E, L_z)$ ($\lambda > 0$) with support extending strictly beyond the disk core ($r_{\mathrm{halo}} > r_{\mathrm{disk}}$) strictly and arbitrarily extends the regular convergent $L_0$ interval toward stronger flattening ($L_0^{\mathrm{fold}}(\lambda) < L_0^{\mathrm{fold}}(0)$) under identical total Komar mass $\mathcal{M}_K = 1$, outer boundary conditions, axis regularity, residual tolerance, numerical update (undamped Picard $\theta=1$, damped Picard $\theta=0.5$, and Anderson $m=3$), and initialization protocol.
- **Exact mechanism & scaling**: Pure-disk breakdown at $L_0^{\mathrm{fold}}(0) \approx 1.424$ ($E_0 = 0.942, k = 1.5$) is a continuum saddle-node bifurcation ($\mu_{\max}(DF) \nearrow +1$); below $L_0^{\mathrm{fold}}(0)$, grid-collapsed 1-cell singular equatorial rings fail 3-level mesh refinement ($1/K$ explodes $>10^3\times$, $GRV_2 \approx 44\%$). The halo suppresses the equatorial self-focusing eigenvalue $\mu_{\mathrm{flat}}$ below $+1$ along the analytical invariant $f_{\mathrm{disk}}^{\mathrm{crit}} a_{\max}^2 \ln a_{\max} \approx 2.0$, giving $L_0^{\mathrm{fold}}(\lambda) \sim \Lambda_{\max}^{\mathrm{halo}} / \sqrt{\ln\lambda} \to 0$.
- **Separate disk vs. halo thickness**: Measured strictly separately from the spheroidal halo ($\mathrm{asp}_{\mathrm{rms,halo}} \in [0.75, 0.97]$), the disk component attains genuinely smaller thickness than any pure disk ($\mathrm{asp}_{\mathrm{rms,disk}}$ drops from $0.469$ at $\lambda = 0$ to $0.364$ at $\lambda = 1, f_d = 56.7\%$; $0.336$ at $\lambda = 5, f_d = 35.3\%$; $0.306$ at $\lambda = 100, f_d = 13.2\%$; and $0.174$ at $\lambda = 10^8, f_d = 3.9\%$), verified under 3-level nested refinement ($48\times 24 \to 96\times 48 \to 144\times 72$), outer-radius convergence ($R = 50, 80, 120$), alternative disk/halo profiles, and rotating 4-PDE spacetimes ($\omega \ne 0$). We also document the fixed-$L_0$ potential-shallowing effect, the disk-to-annulus crossover at large $\lambda$, and the failure of super-condensed ($k_h = 2.5$) unstable halos.

## Files

- [proof.md](proof.md): Complete mathematical formulation, Fréchet stability proof, asymptotic scaling law, and full numerical tables.
- [verify_all.py](verify_all.py): Self-contained Python/SciPy Q1 polar FEM Einstein–Vlasov solver (both static 3-PDE and rotating 4-PDE) and automated 6-part verification suite.
- [verification_output.txt](verification_output.txt): Exact execution log of `verify_all.py` passing all 6 checks.
- [log.md](log.md): Chronological research and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory.
- [SHA256SUMS](SHA256SUMS): SHA-256 integrity manifest for all tracked files.

## Reproduce

```bash
python3 verify_all.py --workers 4
```

Requires Python 3.10+ with `numpy` and `scipy`. All 6 checks assert quantitative accuracy against exact 1D TOV ODEs, $M_{\mathrm{flux}} = M_K = 1$, relativistic virial balance $GRV_2$, Einstein's auxiliary constraint Eq. (16), and 3-level nested mesh refinement.
