# PC-003242: Microscopic Theory of Protocol-Dependent Rattler Concentrations in Jammed Hard-Sphere Packings

Complete analytical derivation and multi-protocol numerical verification for Physics Commons open problem **PC-003242** (`PC-3242`, posed in Charbonneau, Kurchan, Parisi, Urbani, and Zamponi, *Annu. Rev. Condens. Matter Phys.* **8**, 265–288 (2017), `arXiv:1605.03008`).

## Main Results

1. **Primal-Dual Blocking-Simplex Theorem (`proof.md`, Theorem 1).**
   - Defines the exact uniform-compression blocking strain $s_i^{\mathrm{block}} = \min_{S \in \mathcal{S}_+(i)} \sum_{a=0}^d w_a^{(S)} h_{ij_a}$ (and individual inscribed cage clearance $\delta_i^{\mathrm{cage}} = (R_{\mathrm{cage},i} - R_i)/R_i$) via LP strong duality and Carathéodory's theorem; proves $s_i^{\mathrm{block}} = 0$ iff sphere $i$ is strictly locally mechanically blocked. Cross-checked in $d=2,3,4$ against SciPy HiGHS to $\le 4.7 \times 10^{-15}$.

2. **Non-Affine Self-Cancellation, Multi-Contact Weak-Force Cancellation, and Zero-Parameter Pre-Jamming Prediction (`proof.md`, Theorem 2).**
   - By force balance $\sum_a (w_a/\sigma_{ij_a})\hat{\mathbf{n}}_{ij_a} = \mathbf{0}$, particle $i$'s own non-affine displacement cancels identically from $\delta s_i^{\mathrm{block}}$, separating protocols by their cage-breathing fraction $\beta_{\mathrm{na}}(\mathcal{P}) = 1 - \mathrm{med}_{\mathcal{B}}[s^{\mathrm{block}}]/\epsilon_{\mathrm{rem}}$ (`SLP`: $0.85\text{–}0.93$, `LS`: $0.29\text{–}0.36$, `LS-SWAP`: $0.046\text{–}0.162$).
   - Because $w_a \propto f_a$ and $h_a \sim \epsilon_{\mathrm{rem}}/f_a$, the single-contact weak-force divergence $1/f_a$ cancels identically in $w_a h_a$; large backbone blocking strains require all $d+1$ contacts to be simultaneously weak, producing the universal critical backbone log-tail exponent $\alpha_{\mathrm{block}}(d) = (d+1)(1+\theta_e)$ ($\theta_e = 0.42311$).
   - Combined with a SWAP-invariant two-snapshot Critical Gaussian–Pareto($\alpha_{\mathrm{block}}(d)$) EM separation (below jamming) and two-snapshot linear-deflation Normal+Exponential EM (above jamming), the **zero-free-parameter** predictor collapses measured $x_r$ across **18 distinct protocol/dimension/composition ensembles** ($d=2,3,4$; monodisperse, bidisperse, polydisperse; 10 protocols) with **$R^2 = 0.8682$, Pearson $r = 0.9360$, $\mathrm{MAE} = 0.0089$, and mean single-particle $\mathrm{AUROC} = 0.9314$**.

3. **Contact-Conditioned Pruning Cascade & Cage-Wall Hypostaticity (`proof.md`, Theorem 3).**
   - Derives $\mathcal{A}_{\mathrm{casc}}^{\mathrm{pred}} = 1 + \bar{z}_{r\to b}\,p_{\mathrm{destab}} / (1 - d\,p_{\mathrm{destab}}^{(2)})$ using contact-conditioned degree-$(d+1)$ instability on primary-to-non-primary edges (verified across 19 ensembles: **Pearson $r = 0.8820$, $\mathrm{MAE} = 0.0416$**), explaining polyrattler clusters and the universal hypostaticity of rattler-enclosing walls ($Z_{\mathrm{wall}} < 2d \le Z_{\mathrm{bulk}}$ across all tested 2D, 3D, and 4D ensembles).

4. **Exact Radical-Voronoi Volume Partition & Log-Cage-Mismatch Covariance Identity (`proof.md`, Theorem 4).**
   - Proves $\varphi_J^{-1} = (1 - x_r^{\mathrm{vol}})/\varphi_{\mathrm{bb}}^{\mathrm{loc}} + x_r^{\mathrm{vol}}/\varphi_{\mathrm{ratt}}^{\mathrm{loc}}$ (verified to residual $3.33 \times 10^{-16}$) and $\mathrm{Var}(\eta) = \mathrm{Var}(\zeta) + \mathrm{Var}(\xi) - 2\,\mathrm{Cov}(\zeta,\xi)$ (residual $3.35 \times 10^{-17}$).
   - Quantitatively resolves both **matched-$\varphi_J$ protocol differences** (at $\varphi_J \approx 0.674 \pm 0.002$ in 3D polydisperse $\Delta=0.23$, `LS-eq63` gives $x_r = 0.1031$ vs `LS-SWAP-med` $x_r = 0.0641$) and the opposite signs of $dx_r / d\varphi_J$ along the passive $J$-line (Ozawa et al. 2017) versus SWAP+TDOF compression (Hoy 2025, where SWAP collapses pre-jamming mismatch variance $\mathrm{Var}(\eta)$ by **$75.2\times$** at fixed $P(\sigma)$).

## Repository Contents

- `proof.md` — Complete analytical proofs of Theorems 1–4, full quantitative tables, scope/limitations, and verified references.
- `verify_all.py` — Self-contained Python 3 + embedded C++17/OpenMP verification suite (7 checks across 141 independent jammed packings).
- `verification_output.txt` — Full recorded output of `python3 verify_all.py` (`"all_passed": true`).
- `log.md` — Chronological derivation, simulation, and debugging log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest for all tracked files.

## Quick Verification

Requires Python 3.9+, `numpy`, `scipy`, and `g++` (C++17 with OpenMP):

```bash
python3 verify_all.py --workers 16
```

## Contributor & License

- **Contributor:** `Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver`
- **License:** Text and data under CC BY 4.0; code under Apache-2.0.
