# PC-007391: Origin of the Inflaton Probability Peaks Around Trapped Patches

**Problem:** Physics Commons `PC-007391` (`cosmology`, $d=2$, $\mathrm{imp}=1$)
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), `https://github.com/QingyunQian`)
**Status:** Complete analytical and numerical solution, independently verified across 8 suites.

## Summary of Main Results

1. **Dynamical Mechanism Selecting the Subsidiary Peaks (Discrete Lattice Coordination-Number Quantization After Sub-Grid Wall Collapse):**
   - In the continuum 3+1D FLRW field theory ($\Delta x \to 0$), Hubble expansion thins the comoving domain wall around every trapped patch as $w_{\mathrm{comov}}(N) \sim (a H)^{-1} \propto e^{-N}$, producing a smooth, strictly monotonic logarithmic boundary profile $\phi_{\mathrm{cont}}(s, N_{\mathrm{end}}) \simeq \phi_{\mathrm{bulk}}(N_{\mathrm{end}}) + |v_{\mathrm{SR}}|\ln(s_*/s)$ and a smooth, strictly decreasing exponential 1-point PDF tail with **zero subsidiary peaks**.
   - On a finite cubic lattice ($\Delta x = L/N_{\mathrm{pts}} = 10/512 = 0.01953125$ in Caravano, Franciolini & Renaux-Petel, `arXiv:2604.03628`), the shrinking wall collapses below $\Delta x$ at $N_{\Delta x} = -\ln(H_{\mathrm{code}}\Delta x) - 2 \approx 2.50$. Thereafter, each escaping site in the 1-cell boundary shell around a trapped patch experiences a discrete Laplacian pullback quantized by its integer number $n \in \{1, 2, 3\}$ of trapped nearest neighbors.
   - Exact $d$-dimensional **Crofton digital-surface geometry** proves that a generic smooth isotropic interface on $\mathbb{Z}^d$ has **exactly $d$** macroscopic first-shell coordination classes ($n = 1, 2, 3$ in 3D, with closed-form weights $p_1 = 0.447850$, $p_2 = 0.299657$, $p_3 = 0.252493$, and exact neighbor-transition matrix $C_{n\to m}$ having positive focusing eigenvalues $3.4506, 5.1973, 6.3173$). The resulting zero-free-parameter Crofton boundary ODE predicts both the peak positions (`2.6371, 2.6428, 2.6469` vs `2.6354, 2.6420, 2.6465` in Case `-0`, and `2.5825, 2.5921, 2.5992` vs `2.5832, 2.5929, 2.5995` in Case `-1`) and the universal spacing ratio $(u_3^*-u_2^*)/(u_2^*-u_1^*) = 0.7217$ (observed `0.684` / `0.688`).
   - Six independent lattice tests confirm this conclusively: exact 1-to-1 $n$-stratification, seed invariance ($< 0.0002$), 4th-order stencil upward shift, 27-point isotropic stencil destruction, rigid $+|v_{\mathrm{SR}}|\ln 2$ shift and $f_n \propto \Delta x \to 0$ vanishing under grid refinement, 2+1D reduction to exactly 2 subsidiary peaks, and 1+1D radial continuum vs lattice-scale coarsening.

2. **Answer to Question 2 (Failure of Correlated Rare-Trajectory / Extreme-Value Statistics):**
   - **No:** Neither correlated separate-universe rare-trajectory statistics nor extreme-value order statistics of correlated patches can predict the subsidiary peak positions, spacings, or existence.
   - Under gradient-free evolution ($\nabla^2\phi = 0$), the ensemble-averaged 1-point PDF is identically invariant to spatial correlations between neighboring patches and has zero subsidiary peaks (strictly monotone exponential tail from energy dissipation $dE/dN \le 0$ and saddle-point delay). Switching off gradients at $N = 1.5$ on the identical 3D correlated field eliminates all subsidiary peaks and collapses conditional $n=1,2,3$ separation from $>3\sigma$ to $\sim 1\sigma$.
   - Extreme-value order statistics ($\Delta\phi_{\mathrm{EVS}} \sim \sigma_\phi / \ln N_{\mathrm{eff}}$) is refuted by $512\times$ box-volume invariance at fixed $\Delta x$, macroscopic peak volume fractions ($\sim 11\%$ vs $\sim 1/N_{\mathrm{eff}} \sim 10^{-4}$), deterministic seed invariance, and $\Delta x$/stencil dependence. Correlated excursion-set geometry determines only the specific boundary area $S_V$ (the *overall amplitude* $f_{\mathrm{shell}} \propto S_V\Delta x$ of the boundary shell, or the prefactor of the continuum exponential tail).

## Repository Contents

- `proof.md` — Full analytical derivations (Theorems 1–3, exact Crofton $S^2$ integrals and transition matrix $C_{n\to m}$) and complete numerical synthesis.
- `verify_all.py` — Self-contained Python + embedded C++17/OpenMP verification suite reproducing the 4-stage potential, Mukhanov–Sasaki spectrum, 0D/1+1D/2+1D/3+1D FLRW dynamics, stencil/$\Delta x$ diagnostics, and correlated separate-universe null test.
- `verification_output.txt` — Exact captured stdout from executing `verify_all.py` (all 8 verification suites passing).
- `log.md` — Research log documenting hypotheses tested, false leads ruled out, and exact discovery trajectory.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported directly from the solver session transcript.
- `SHA256SUMS` — SHA-256 checksums for all committed files in this directory.

## How to Reproduce

```bash
python3 verify_all.py
```

Requires Python 3 with `numpy` and `scipy`, plus a C++17 compiler with OpenMP (`g++`).
