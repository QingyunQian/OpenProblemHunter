# Research Log — PC-007391

## Chronological Discovery & Verification Trajectory

1. **Source Identification and Primary Data Extraction**
   - Resolved `doi:10.1103/rzyb-52jx` to Caravano, Franciolini & Renaux-Petel, *Lattice simulations of scalar-induced gravitational waves from inflation* (`arXiv:2604.03628`, Phys. Rev. D 2026), along with companion papers `arXiv:2410.23942`, `arXiv:2506.11795`, `arXiv:2403.12811`, `arXiv:2601.03231`, `arXiv:2401.10212`, the `InflationEasy` codebase, simulation animations, and the Zenodo benchmark dataset (`doi:10.5281/zenodo.19387301`).
   - Identified the exact multi-peak benchmark in Section VI (`Trapping and peak structure`, Figs. `PDF_etaIII_m5` and `PDF_snap`): the 4-stage Large-NG USR–CR–SR potential ($\eta_{\mathrm{II}}=8, \eta_{\mathrm{III}}=-5, \eta_{\mathrm{IV}}=0, \delta N = 0.20, \Delta N = 0.86$ for $\mathcal{P}_{\zeta,\mathrm{tree}}^{\max}=1$, $512^3$ lattice, $L=10$, $\Delta x = 0.01953125$).
   - Extracted exact final-time peaks from the benchmark histograms: Case `-0` (`2.62020, 2.63542, 2.64200, 2.64649`, ratio $\Delta\phi_{34}/\Delta\phi_{23} = 0.6843$) and Case `-1` (`2.55891, 2.58316, 2.59286, 2.59953`, ratio $0.6875$).

2. **Falsification of Initial Hypothesis (Well-Oscillation Shell Shedding)**
   - Computed potential extrema from the exact reconstructed potential: $\phi_{\max} = 2.684832$ ($V''/H^2 = -30.74$, $\lambda_+/H = 4.244$) and $\phi_{\min} = 2.700067$ ($V''/H^2 = +18.76$, $\omega_{\min}/H = 4.064$, oscillation period $T_{\mathrm{osc}} = 1.546$ $e$-folds).
   - Ruled out local-minimum oscillation shedding on three decisive grounds: (i) in 0D separate-universe dynamics, $dE/dN \le 0$ forbids any bounce-escape (`0` out of `1001` trajectories); (ii) time-resolved histogram tracking of the $512^3$ simulation revealed that the trapped fraction $\mathcal{F} = 0.4408$ is strictly constant after $N = 2.67$ — before Peaks 2–4 bifurcate ($N = 2.78\text{--}3.13$); and (iii) $T_{\mathrm{osc}} |v_{\mathrm{SR}}| = 0.0280$ is $4\text{--}6\times$ larger than the observed peak spacings.

3. **Breakthrough Discovery: Sub-Grid Wall Collapse & Discrete Coordination-Number Quantization**
   - Observed from the animation and time-resolved histograms that Peaks 2–4 appear precisely around $N_{\Delta x} = -\ln(H_{\mathrm{code}}\Delta x) - 2 \approx 2.50$ when the exponentially shrinking comoving wall thickness $w_{\mathrm{comov}} \sim (a H)^{-1}$ drops below $\Delta x = 0.01953$.
   - Tested a high-resolution 1+1D radial FLRW PDE ($\Delta r = 0.00098$): proved the true continuum wall profile is strictly monotonic and logarithmic (`non_mono_outside = 0`, zero subsidiary peaks). Coarsening solely to $\Delta r = 0.0196 = \Delta x_{512}$ immediately locked the first escaping cell to `2.6352`, matching Peak 2 (`2.6354`) to $0.0002$.
   - Ran 3+1D FLRW lattice simulations stratified by trapped 6-neighbor count $n \in \{0, 1, 2, 3, 4\}$: discovered an exact 1-to-1 bijection between Peaks 1, 2, 3, 4 and $n = 0, 1, 2, 3$ (`2.620, 2.6356, 2.6417, 2.6464`), invariant across seeds (`< 0.0001`) and across a $512\times$ box-volume change ($64^3, L=1.25$ vs $512^3, L=10$).

4. **Six Independent Confirmations & Exact Crofton Theory**
   - **Stencil-order test:** 4th-order stencil ($w_1 = 4/3$) shifted all $n \ge 1$ peaks upward by $+0.0011\text{--}+0.0017$.
   - **Isotropy test:** 27-point isotropic Mehrstellen stencil shattered and merged the 3 discrete peaks into a dense shelf.
   - **Continuum-limit $\Delta x$-scaling:** Halving $\Delta x$ at fixed $k_{\max}=60$ rigidly shifted every $n \ge 1$ peak upward by $\approx +|v_{\mathrm{SR}}|\ln 2 \approx +0.011$, halved boundary volume fractions $f_n \propto \Delta x \to 0$ (and $f_4 \propto \Delta x^2$), and spawned a second-shell ($d=2$) peak at `2.637`.
   - **2+1D dimensionality test:** At the same $\Delta x$, a $256^2$ lattice produced **exactly 2** macroscopic subsidiary peaks ($n=1,2$, $f_3/f_2 \approx 0.012$), confirming the $d$-dimensional digital-surface theorem.
   - **Exact Crofton digital-surface geometry:** Derived closed-form $S^2$ ratios $(p_1, p_2, p_3) = (0.447850, 0.299657, 0.252493)$, exact $3\times 5$ transition matrix $C_{n\to m}$ (with $C_{3\to 3}=0$), focusing eigenvalues $(3.451, 5.199, 6.317)$, universal spacing ratio $0.7206$, and zero-free-parameter Crofton ODE matching both Case `-0` and Case `-1` to $\lesssim 0.001$.

5. **Definitive Resolution of Question 2 (Correlated Rare-Trajectory & EVS Null Tests)**
   - Proved analytically that gradient-free separate-universe evolution makes $\mathbb{E}[P(\phi, N_{\mathrm{end}})]$ identically invariant to spatial correlations and strictly unimodal with a monotone exponential tail.
   - Executed the direct correlated separate-universe control ($\kappa_{\mathrm{grad}}\to 0$ at $N = 1.5$ on the identical 3D correlated field): confirmed `0` subsidiary peaks, shifted conditional means (off by $0.010\text{--}0.014$), $2\text{--}3\times$ wider dispersions, and collapsed separations ($\sim 1\sigma$ vs $>3\sigma$).
   - Refuted extreme-value order statistics ($\sigma_\phi/\ln N_{\mathrm{eff}}$) via $512\times$ box-volume invariance, macroscopic volume fractions ($\sim 11\%$ vs $10^{-4}$), deterministic seed invariance, and $\Delta x$/stencil dependence.

6. **Self-Contained Verification Packaging**
   - Packaged all 8 verification checks into `verify_all.py` (reconstructing the exact 4-stage potential analytically from $\eta_H(N)$ with zero external data dependencies), executed on remote compute, and recorded exact outputs in `verification_output.txt`.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14334#issuecomment-8211914344) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/4725df7d758a34517479e02a859a7c5314bd3228/problems/cosmology/PC-007391-inflaton-trapped-patch-peaks). The reviewer requested a fixed-volume test against Section VI. The new driver matches both initial field and velocity coefficients and separates conditional modes from maxima of the full histogram.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
