# PC-015716: Can wall-induced yielding be described by a boundary condition on the SGR noise temperature?

**Verdict:** **No — not across the full shear gap and overstress range via a boundary condition on the scalar SGR noise temperature $x$ alone.** Instead, exact analytical theorems, dual-engine spatial-SGR computations (deterministic Gauss–Legendre integral BVP + independent stochastic Waiting-Time Monte Carlo), 118 constant-normal-pressure 2D polydisperse dense-emulsion simulations across 7 controlled wall geometries, and direct tests against published microfluidic and lattice-Boltzmann benchmarks establish a sharp, quantitative **regime-separated resolution**:

| Physical regime / test | Verdict for scalar-$x$ wall BC | Key quantitative evidence |
| :--- | :--- | :--- |
| **Interfacial slip separation** | **Mandatory prerequisite** | At sub-yield $\sigma_0 = 0.0028 < \sigma_Y = 0.00308$, smooth wall W1 exhibits $98.49\%$ interfacial slip ($V_{\mathrm{wall}} = 0.02433$ while true $\dot\gamma_{\mathrm{eff}} = 1.69\times 10^{-5}$). In asymmetric smooth–rough Poiseuille flow, slip contrast migrates the zero-stress plane so $|\sigma_{\mathrm{top}}|/\sigma_{\mathrm{bot}}$ rises up to $2.61\times$. |
| **Static (driving-independent) $x_w$** | **Falsified** | Any static $x_w > 1$ yields spontaneous zero-stress rearrangements $Y \to (x-1)/x > 0$ ($Y = 0.1819$ at $x=1.20,\dot\gamma=10^{-5}$) and zero local yield stress, falsified by arrested sub-yield MD across all 7 walls ($\dot\gamma_{\mathrm{eff}} \le 2.28\times 10^{-5}$). Admissible boundary conditions must be **surface-activity/slip-coupled**. |
| **Inner structural layer ($y \lesssim 2.5\,d$)** | **Falsified (Theorem 2)** | Any $x$-BC obeys a wall-independent invariant $Y_{\mathrm{pl}} = \mathcal{F}_{\mathrm{SGR}}(\dot\gamma,\sigma)$ and monotonicity on $[0,H/2]$. In constant-$P_{yy}$ MD at identical $(\sigma_0 = 0.0160, \dot\gamma \approx 0.0085)$, flat sticky wall W2 yields $R_{T1}/\dot\gamma = 1.054$ whereas grooved wall W5 yields $1.264$ ($+20\%$) and tall-post W7 yields $0.941$ ($+34\%$ spread), accompanied by layering oscillations ($\Delta\phi \sim \pm 0.20$) and T1 anisotropy ($\mathrm{aniso}_0 = 0.020$ vs bulk $0.16\text{--}0.20$). |
| **High-overstress bulk/wall flow ($\sigma/\sigma_Y \gtrsim 1.4$)** | **Falsified for constant-$\Gamma_0$ SGR (Theorem 4)** | Standard exponential-prior SGR ($\rho(E)=e^{-E}$) undergoes a **fluidization-inversion** ($\partial_x \sigma_{\mathrm{SGR}} = 0$) at $\tilde{\dot\gamma}_{\mathrm{inv}}(0.50) = 0.80103$, $\sigma_{\mathrm{inv}}/\sigma_Y = 1.4097$, above which raising $x$ hardens the glass. Even barrier-capped SGR retains an $x$-independent viscous floor $\sigma_{\mathrm{cap}}(\tilde{\dot\gamma},\infty) = \tilde{\dot\gamma}$, capping Goyon et al. (2008) wall fluidization at $\le 1.25\times$ vs the measured $2.61\times$ at $\sigma_w = 82\,\mathrm{Pa}$ ($7.07\,\sigma_Y$; rough-wall HB fit $\sigma_w = 2.95 + 7.75\,\dot\gamma_w^{1/2}$, $R^2 = 0.99944$). |
| **Outer cooperative zone ($y \ge 2.0\,d$, coarse-grained $\Delta y = d$, fluidity-renormalized)** | **Quantitative success (Theorems 1, 3, 5)** | Across all 7 walls, $R_{T1}/\dot\gamma$ collapses to wall-independent constants ($\mathrm{CV} = 0.90\text{--}2.77\%$). One universal cooperativity length $\xi^*(\sigma_0) \in \{1.69, 1.67, 1.20\}\,d$ fits $\dot\gamma(y)$ across all 7 walls ($R^2 = 0.893\text{--}0.957$) and predicts $R_{T1}(y)$ out-of-sample with **zero extra parameters** ($R^2 = 0.855\text{--}0.904$) via finite-strain events $Y_{\mathrm{pl}}$ (not bare SGR hops $Y$). In viscosity-bifurcating Model 1 ($x_0=0.30, a=2.0$), our exact Maxwell stress $\sigma_{\mathrm{coex}} = 0.6745$ matches Fielding–Cates–Sollich ($0.675 \pm 0.005$) and WTMC confirms wall-nucleated global bulk yielding across $x_{\mathrm{nucl}}(0.72) = 0.5643$. |

## Directory contents

- [`proof.md`](proof.md): Complete analytical derivations (Theorems 1–5), dual-engine spatial-SGR BVP/WTMC cross-checks, 7-wall constant-pressure microscopic emulsion study, and benchmarks against published experimental/LB data.
- [`pc15716_sim.cpp`](pc15716_sim.cpp): Self-contained C++17 + OpenMP dual-engine simulator (deterministic exact-integral spatial SGR, independent stochastic WTMC spatial SGR, and 118-run constant-$P_{yy}$ 2D bidisperse Durian emulsion MD with exact Voronoi/Delaunay T1 detection).
- [`verify_all.py`](verify_all.py): End-to-end verification driver (Python 3 standard library only) compiling and running `pc15716_sim.cpp` and checking all 16 automated quantitative gates.
- [`verification_output.txt`](verification_output.txt): Verbatim output of `verify_all.py` (`16/16 CHECKS PASSED`, runtime `141.9s`).
- [`log.md`](log.md): Chronological research and verification log, including intermediate pitfalls encountered and resolved.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory exported directly from the solver session transcript.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 manifest for all committed files in this directory.

## How to reproduce

Requires `g++` (C++17 with OpenMP) and Python 3.10+ (standard library only):

```bash
shasum -a 256 -c SHA256SUMS
OMP_NUM_THREADS=16 python3 -B verify_all.py
```

## Author

Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) (`https://github.com/QingyunQian`).
