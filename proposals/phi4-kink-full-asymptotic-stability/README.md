# Full Asymptotic Stability of the One-Dimensional $\phi^4$ Kink under Arbitrary Small Energy-Space Perturbations

This proposal formalizes the landmark open problem in nonlinear dispersive PDEs asking whether the static (and Lorentz-boosted) topological kink $H(x) = \tanh(x/\sqrt{2})$ of the classical $(1+1)$-dimensional $\phi^4$ equation $\partial_t^2 \phi - \partial_x^2 \phi + \phi^3 - \phi = 0$ is globally asymptotically stable in the local energy norm under **arbitrary** (non-odd) sufficiently small perturbations in $H^1(\mathbb{R}) \times L^2(\mathbb{R})$. Although odd-perturbation stability (Kowalczyk–Martel–Muñoz, *J. AMS* 2017), finite-time $T \sim \varepsilon^{-4}$ control for localized data (Delort–Masmoudi, *Mem. EMS* 2022), full sine–Gordon kink stability (Chen–Lührmann 2024), and moving-kink stability with one internal mode and **no threshold resonance** (Chen–Li–Yang, `arXiv:2611.13279`, Nov 2026) have all been established, the exact $\phi^4$ kink simultaneously carries an even translation zero mode ($\lambda_0 = 0$), an odd internal shape mode ($\lambda_1 = 3/2$), and an even threshold resonance $R(x) = 1 - \frac{3}{2}\operatorname{sech}^2(x/\sqrt{2})$ at the continuum edge $\lambda = 2$, leaving unrestricted global asymptotic stability open.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission.
- `verify.py` — Quantitative calibration and negative-control script verifying the exact kink ODE and Lorentz-boosted invariants, the linearized Pöschl–Teller spectral triple and even threshold resonance, the exact reflectionless distorted-Fourier Fermi golden rule amplitude at $k_0 = 2$, the Chen–Li–Yang $\eta$-perturbation bifurcation ($\eta > 0$ removing the resonance vs. $\eta < 0$ bifurcating an even bound state), and symplectic Störmer–Verlet energy conservation for odd vs. unrestricted perturbations (`< 0.1 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
