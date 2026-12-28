# PC-004587: First Higher-Genus JT Spectral Correlator from Periodic Orbits in One Hyperbolic System

## Summary

We resolve Physics Commons problem **PC-4587** (`PC-004587`), determining whether the orientable Jackiw–Teitelboim (JT) gravity genus-one connected two-boundary amplitude
$$Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2) = \frac{\sqrt{\beta_1\beta_2}}{12\pi}\Big[2\big(\beta_1^2 + \beta_1\beta_2 + \beta_2^2\big) + 4\pi^2(\beta_1 + \beta_2) + 3\pi^4\Big]$$
can be obtained from correlations between periodic geodesics of a single high-dimensional compact hyperbolic manifold $\mathcal{K} = \mathbb{H}^f/\Gamma$ (with generic $U(1)$ Aharonov–Bohm fluxes breaking time-reversal symmetry, $\kappa = 1$) beyond the universal late-time approximation.

**Determination: No beyond the universal late-time ($\tau$-scaling) approximation.**

While non-perturbative Riemann–Siegel / Selberg-zeta periodic-orbit resummation folded with the $f \to \infty$ Schwarzian Plancherel density reproduces the leading late-time genus-one coefficient $-\frac{t^3}{6\pi}$ along $\beta_{1,2} = \beta \pm it$ for $t \gg t_{\mathrm{cross}} = \beta^{1/4} e^{S_0/2}$, every single-system periodic-orbit smoothing and coarse-graining protocol fails to reproduce $Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2)$ as a function of $(\beta_1, \beta_2)$ beyond that universal limit. We prove five quantitative theorems covering: (1) 2D Laplace uniqueness, Hadamard energy correlator regularity, and the $Z_{1,1} = 0$ tadpole obstruction; (2) exact $f$-dimensional encounter cancellation under semiclassical smoothing vs. cutoff-dependent non-cancellation, $(\beta_1+\beta_2)$ poles, and a super-exponential classical-vs-quantum phase-space catastrophe $\operatorname{Vol}(S\mathcal{K})/e^{S_0} \sim (4\pi e/f)^f \to 0$ under finite-resolution length coarse graining; (3) the exact non-perturbative Riemann–Siegel length-correlation crossover $\Psi_{\mathrm{RS}}(u)$ yielding $-e^{-S_0/2}\mathcal{I}(\beta_1,\beta_2)$ at finite $(\beta_1, \beta_2)$ and zero $\mathcal{O}(e^{-2S_0} t)$ term at late times; (4) explicit deviations from the Airy soft edge and finite-$f$ matrix-model recursion; and (5) exact high-temperature systole suppression, $\mathrm{SO}(f-1)$ Haar stability-factor deviations $(1-e^{-2l})^{-3}$, and homology-sector explosion under flux averaging.

## Files

- `proof.md` — Complete mathematical proofs of Theorems 1–5, explicit statement of all smoothing and scaling limits, and quantitative comparison tables.
- `verify_all.py` — Independent symbolic (`sympy`) and high-precision numerical (`mpmath`, `scipy`, `numpy`) verification suite covering all 7 analytical/numerical blocks.
- `verification_output.txt` — Verbatim execution log confirming all 7 verification blocks pass with zero errors.
- `log.md` — Research and verification audit trail.
- `trace/session_trajectory_redacted.jsonl` — Redacted full chronological session trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest for all tracked files.

## Reproducing the Verification

```bash
python3 verify_all.py
```

Requires Python 3 with `sympy`, `mpmath`, `numpy`, and `scipy`.
