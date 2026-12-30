# Research Log — PC-015725

## Phase 1: Literature Verification & Exact Convention Audit
- Downloaded and directly verified ten core references: Hiyama & Kamimura (2014, arXiv:1409.2501), Yates & Blume (2022, arXiv:2202.02161), Yan & Blume (2015, arXiv:1508.00081), Blume (2015, arXiv:1506.05668), Wang et al. (2012, arXiv:1201.1176), Naidon, Endo & Ueda (2014, arXiv:1208.3912), von Stecher (2011, arXiv:1106.2319), Naidon & Endo (2017, arXiv:1610.09805), Bazak et al. (2019, arXiv:1812.00387), and Motovilov et al. (1999, arXiv:physics/9910016).
- Reconciled Hiyama & Kamimura's hyperradius $R_N^2 = \frac{2}{N}\sum_{i<j} r_{ij}^2$ (effective mass $m/2$, kinetic prefactor $-\hbar^2/m$) with Yates & Blume's $\rho_N = R_N/\sqrt{2N}$ ($M = N m$, invariant $M\rho_N^2 = \frac{m}{2}R_N^2$). Identified the printed sign typo $-E_A^{(v)}$ in Eq. (2.6) of arXiv:1409.2501 (confirmed that Eq. (2.5) gives $+E_A^{(v)}$).

## Phase 2: Exact Two-Body Calibration & Analytical Derivations
- Built a fourth-order Numerov two-body calibration code for all 15 potentials (`LM2M2`, `TTY`, `HFD-B`, `HFD-HE2`, `HS_vdW`, `LJ24`, `LJ18`, `LJ12`, `LJ10`, `LJ8`, `LJ7`, `SR100`, `SR20`, `Exp6`, `Soft6`).
- *Debug note 1:* An early Numerov implementation accidentally wrote `2*(1 - 10*h^2/12*k^2)` instead of `2 - 10*h^2/12*k^2`, doubling the effective potential; fixing this immediately reproduced all four $^4\mathrm{He}$ dimer energies and scattering lengths to 4–5 significant digits against [1, 2, 10] and reproduced the exact analytic Bessel root $r_{\mathrm{hs}} = \sqrt{2/j_{1/4,1}} = 0.8480535$ for `HS_vdW`.
- Proved Theorems 1–4 analytically:
  - **Theorem 1:** Exact Sturm–Liouville identity for $U_N^{(v)}(R_N)$ isolating the nonnegative Fisher repulsion $Q_{\mathrm{na}}^{(v)}(R_N)$ and multichannel avoided-node spikes.
  - **Theorem 2:** 3D simplex obstruction starting precisely at $N = 5$ ($\det\mathrm{CM}_5 = -5 \neq 0$, $R_5^{\mathrm{pack}} = \sqrt{14/3}\,d$) and Kepler–Hales asymptotic $N^{5/6}$ packing law ($c_{\mathrm{pack}} = 0.605419$).
  - **Theorem 3:** Ruelle stability dichotomy showing $E_N \le -c N^2 + O(N)$ collapse even for strictly positive-core `SR20` ($V(0) = +17.05$, $\hat{V}(0) = -21.13 < 0$).
  - **Theorem 4:** Non-perturbative upper bound $|a_N^{(0)-}|/\tilde{r}_{\mathrm{vdW}} \le 4.1884\,N^{-3/4}/(1 - 3.8385/N) \to 0$ for all $N \ge 4$ on `Soft6` via concavity of the zero-energy $s$-wave radial function and a translation-invariant Gaussian trial state.

## Phase 3: Nonadiabatic C++17 DMC Solver (`dmc_nbody.cpp`)
- Implemented an importance-sampled DMC solver with exact Numerov-matched pair Jastrow factors, UNR drift rescaling, and circular-buffer forward walking for pure hyperradial densities $P_N(R_N)$ and conditional $r_{\min}(R_N)$.
- *Performance & accuracy engineering:*
  - Initial `Walker` design used heap `std::vector` members and nested OpenMP regions inside the step loop, causing allocation overhead and thread-barrier contention on heavily loaded multi-core hardware. Refactoring to a flat fixed-size `Walker` struct with pre-tabulated `Vtab` and single-thread workers parallelized across independent `(pot, N)` jobs yielded a $>100\times$ speedup (~5–15 s per run).
  - Lowering the two-body Jastrow matching energy from $E_{t,2} = -0.04$ to $-0.0025$ (matching the universal zero-energy vdW pair function) and scaling the VMC $\gamma$ search grid by $1/\max(1, (N-2)/2)$ improved VMC energies to $96\text{--}98.5\%$ of exact DMC for $N=3\text{--}6$ and stabilized all runs through $N = 10$.
- Cross-checked physical $^4\mathrm{He}$ ($\lambda=1$) and unitarity benchmarks across `LM2M2`, `TTY`, `HFD-B`, `HFD-HE2`, `LJ12`, `LJ8` against [1, 2, 3] to within $<0.5\text{--}1\%$, plus $\tau \to 0$ convergence checks at $N = 5$ and $N = 10$.
- Completed the full 14-potential $\times$ 6-size ($N = 3, 4, 5, 6, 8, 10$) unitarity matrix, physical $^4\mathrm{He}$ entry-point check, hyperradial barrier extraction, and fine negative-$a$ threshold brackets ($N = 4, 5, 6, 8, 10$).

## Phase 4: Independent Symmetrized ECG Solver (`ecg_nbody.cpp`)
- Implemented an independent C++17 symmetrized Explicitly Correlated Gaussian solver with SVM basis selection for $N = 3, 4, 5$ ($v = 0, 1$) and exact analytic Dirichlet–Beta hyperradial densities.
- *Dead end documented:* Random-width ECG converges slowly on $10^6\text{ K}$ hard-core $^4\mathrm{He}$ potentials at $N \ge 4$ without specialized geometric-progression channel coordinates; therefore DMC provides the definitive hard-core results ($N = 3\text{--}10$), while ECG independently cross-validates finite-core potentials (`Soft6`, `Exp6`, `SR20`, `SR100`) to $0.03\text{--}0.23\%$ and resolves excited states $v = 1$ with zero Monte Carlo noise.
- *Debug notes 2 & 3:*
  - Initial 12-point Gauss–Legendre integration of the $N = 4$ Beta$(3, 3/2)$ density $\propto s^2\sqrt{1-s}$ suffered $O(10^{-3})$ quadrature undershoot at deep `v=1` cancellations due to the endpoint singularity at $s = 1$; substituting $1 - s = t^2$ removed the singularity completely and upgrading to 20-point Gauss–Legendre restored 14-digit positivity at all nodal minima.
  - Removed an unnecessary heuristic sign-flip in $f_N^{(1)}(R)$ near $R_{\mathrm{node}}$, since Theorem 1 proves $P_N^{(1)}(R_{\mathrm{node}}) > 0$ under multichannel coupling and $f_N^{(1)} = +\sqrt{P_N^{(1)}} > 0$ captures the exact smooth Fisher spike directly.

## Phase 5: Unified End-to-End Verification (`verify_all.py`)
- Packaged all 7 analytical and live C++17 verification checks into a single stdlib-only `verify_all.py` script that compiles both solvers fresh and confirms every claim, benchmark, theorem bound, threshold bracket, and convergence check end to end.
