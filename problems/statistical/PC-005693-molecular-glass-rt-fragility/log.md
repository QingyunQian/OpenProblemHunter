# Research & Verification Log — PC-005693

## 1. Literature Analysis & Exact Model Specification
- Fetched and read the complete HTML/LaTeX full texts of Simon, Barrat, and Berthier (`arXiv:2506.21290`, Phys. Rev. X 16, 011035 (2026)) and Ramdin & Lerner (`arXiv:2608.20049`), and verified abstracts of Chong & Kob (`arXiv:0809.0163`) and Tarjus, Kivelson, Mossa, & Alba-Simionesco (`arXiv:cond-mat/0309579`).
- Extracted the exact Simon–Barrat–Berthier (SBB) triangular triatomic model ($\sigma_A=0.9, \sigma_B=1.0, \sigma_C=1.1$, WCA on all pairs, FENE $-33.75\epsilon\ln[1-(r/(1.5\sigma_{ij}))^2]$ on all 3 sides, equilibrium bond length $r_{\mathrm{eq},ab} = 0.960897254\,\sigma_{ab}$, local stiffness $k_{\mathrm{eff}} \approx 981\,\epsilon/\sigma_{ab}^2$, isobar $P = 30\,\epsilon/\sigma_B^3$).

## 2. Engine Engineering, Debugging, and Physical Refinements
- Implemented unified C++17 MD engine (`molglass_sim.cpp`) supporting all 10 model families (`sbb_tri`, `tri_harm`, `tri_rigid`, `bent_tri`, `lin_tri`, `dimer_harm`, `dimer_rigid`, `poly_wca`, `ka_wca`, `ka_lj`) with cell-list neighbor building, RATTLE holonomic constraints, molecular-COM virial pressure $P_{\mathrm{mol}}$ (validated to $8 \times 10^{-5}$ against atomic virial $P_{\mathrm{at}}$ on non-rigid models and exact for RATTLE rigid bodies), and generalized $180^\circ$ angle-bisector flip MC (exact involution with $\Delta U_{\mathrm{intra}} \equiv 0$ for all flexible and rigid triangles, bent trimers, linear trimers, and dimers).
- **Bugs caught and fixed during benchmarking:**
  1. Initial naive $O(N)$ flip-energy loop was replaced with an $O(1)$ cell-grid lookup (`mol_inter_energy_cell`), accelerating equilibration ~30×.
  2. Initial energy-curvature $(U_+ + U_- - 2U_0)/\gamma^2$ FIRE estimate for $G_{\mathrm{IS}}$ suffered cancellation below jamming and on RATTLE rigid molecules; replaced with exact molecular shear-stress central finite difference $(\sigma_{xy}^{\mathrm{mol}}(+\gamma) - \sigma_{xy}^{\mathrm{mol}}(-\gamma))/(2\gamma)$ plus exact tangent-space rigid-body force projection (`project_rigid_forces`), producing clean, positive $G_{\mathrm{IS}}, K_{\mathrm{IS}}$ across all flexible and RATTLE-rigid models.
  3. Separated slow cage-averaged internal correlators (`tau_i1s`, `tau_i2s`) strictly onto the main frame grid so fast short-time lags could not mask slow conformational relaxation.
  4. Exploratory soft harmonic triangle `tri_h30` ($k_b = 30$ without intra-WCA) collapsed under $P = 30$ to $\rho = 1.83$; excluded from stiffness sweep and replaced with (a) intact bond-stretch series `tri_h100 -> tri_h300 -> tri_h1000 -> tri_rigid` ($k_b \ge 100$) plus (b) volume-preserving open hinged triatomic series `bent_k0 -> bent_k5 -> bent_k15 -> bent_k150 -> tri_rigid` ($\rho(T)$ matched to $<1\%$).
  5. Caught strong covariance between $(T_o, \kappa)$ in free 2-parameter parabolic fits; replaced with four degeneracy-free metrics (objective threshold onset $T_o^{(5\%)}$, fixed-$T_o$ $k_{\mathrm{fix}}$, iso-slowdown barrier $Y_{2.5}$, and smooth quadratic-fit Angell steepness $m_{2.5}, m_{3.0}, E_{\mathrm{app}}/E_\infty$) plus sensitivity checks over $n_{\mathrm{hi}} \in \{3,4,5\}$ and onset thresholds $\{3\%, 5\%, 10\%\}$.

## 3. Production Campaign & Independent Verification
- Executed 243 unique equilibrated MD trajectories across 20 matched models (including $M=500$ finite-size control for `sbb_tri`, amorphous low-asphericity dimer `dim_d050`, deep isochoric `sbb_tri_V116`, and independent-seed replicates at deep supercooled temperatures).
- Verified all four analytical theorems and all live MD spot-replays via `python3 verify_all.py` (7/7 suites passed cleanly in ~66s; output saved to `verification_output.txt`).


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14385#issuecomment-8212574490) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/e5abb829cd5041df2c894409a6e5c91e2c3fcb2a/problems/statistical/PC-005693-molecular-glass-rt-fragility). The reviewer identified reversals, short low-temperature runs and size dependence. The analysis now screens raw trajectories before pooling and reports missing estimates along with deletion ranges.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14385#issuecomment-8232298409) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/da0930ab187310a05074d8f00b8db3acd9c36716/problems/statistical/PC-005693-molecular-glass-rt-fragility). I replace the single-model isobar versus isochore contrast with 64 new trajectories. All comparisons below have a matched geometry and independent paired seeds, with an independent equilibration control.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
