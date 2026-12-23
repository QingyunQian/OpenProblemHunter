# PC-005030: Partial Result — Topological Classification and Bulk–Boundary Correspondence of Two-Dimensional Nonlinear Chern Insulators Beyond Linear-Coupling Strength

Partial analytical and numerical resolution of Physics Commons open problem **PC-005030** (*Topological classification and bulk-boundary correspondence of two-dimensional nonlinear Chern insulators beyond linear-coupling strength*).

## Main Results

1. **Part A — When $`C_{\mathrm{NL}}(w)`$ Still Predicts Strip Boundary Spectral Flow at $`|g|w \gtrsim t`$ (`proof.md` §3)**:
   - **Theorem 1 (Frozen-Background / Probe Level)**: Holds for arbitrarily large $`|g|w`$ iff $`\Psi_{\mathrm{bg}}`$ is a periodic Bloch state with gapped $`H_{\mathrm{eff}}[\Psi_{\mathrm{bg}}]`$ at $`E_0`$, compact strip–bulk difference, and $`C_{\mathrm{eff}}(\Psi_{\mathrm{bg}}; E_0) = C_{\mathrm{NL}}(w)`$ (automatic for branch-uniform nonlinearities such as Models I, IIb, and I-sat).
   - **Theorem 2 & Heuristic Illustration 2.1 (Conditional Self-Consistent Strip NLEP Degree Homotopy)**: Casting the fixed-energy $`U(1)`$-equivariant strip NLEP as a square $`(2N+2)\times(2N+2)`$ real map $`\mathcal{F}_{E_0}`$ with auxiliary Hermitian multiplier $\mu$ and global phase-orthogonality gauge (Lemma 2.1), homotopy invariance from the bulk-shifted reference $`H_{\mathrm{ref}} = H_0 + V_{\mathrm{bulk}}(w)`$ proves $`d_{\mathrm{left}}(E_0) = \pm C_{\mathrm{NL}}(w)`$ **conditional on assuming** that $`\partial\Omega_{\mathrm{left}}`$ remains solution-free along the homotopy (heuristically illustrated numerically for Model I-sat at $`|g_{\mathrm{sat}}| = 1.8 > t = 1`$, Block 3).
2. **Part B — Failure Mechanisms of $`C_{\mathrm{NL}}(w)`$ at $`|g|w \gtrsim t`$ (`proof.md` §4)**:
   - **Theorem 3.1 (Failure F1 — Orbital-Selective State Selectivity & Swallowtail Loops)**: In Hamiltonian uniform Kerr QWZ (Model IIa, $u=-1.5, g=-1.5, w=1.0$, exact swallowtail threshold $`|g|w_{\mathrm{sw}} = \sqrt{3}`$), a single smooth Bloch branch has $`C_{\mathrm{NL}} = -1`$ yet $`\Psi_{(0,0)}`$ gives $`C_{\mathrm{eff}} = -1`$ while $`\Psi_{(\pi,\pi)}`$ gives $`C_{\mathrm{eff}} = 0`$ (Block 2).
   - **Theorem 3.2 (Failure F2 — Compact-Tail Obstruction, Exponential Continuum Blow-Up, & Exact Period-Doubling Cascade at $`|g_{\mathrm{eff}}|w_c = t`$)**: Exact 1D discrete cubic map $`y_{x+1} = (\mu(k_y) + g_{\mathrm{eff}} y_x)^2 y_x`$ ($`E(k_y) = \sin k_y`$) on the 2D lattice for both Models I and IIb undergoes an exact flip bifurcation $`F'(y_-) = 3 - 2|\mu| = -1`$ precisely at $`|g_{\mathrm{eff}}|w_c = t = 1`$ ($`|\mu|=2`$) into closed-form period-2 dimerized tails/in-gap bulk states ($`|\mu| \in (2, \sqrt{5})`$) and exact finite-width compact edge modes for $`|\mu| \ge 3\sqrt{3}/2`$ (Block 4).
   - **Numerical Finding 3.3 (Self-induced nonlinear edge state over a linearly trivial bulk, $`L_x = 14, 20, 26`$, $`g w_{\mathrm{avg}} < t`$)**: Model I ($`u=-2.5, g=1.0, W=2.5`$) keeps $`g w_{\mathrm{avg}} = 0.18, 0.125, 0.096 < t`$ and bulk $`u_{\mathrm{eff}} \approx -2.49`$, so it does **not** probe bulk $`|g|w \gtrsim t`$; its gap-crossing edge branch is a self-induced edge state above a linearly trivial bulk (Leykam & Chong, PRL **117**, 143901 (2016), `arXiv:1605.09501`; Maczewsky *et al.*, Science **370**, 701 (2020), Block 5).
   - **Numerical Finding 3.4 (Failure F4 — Coexisting In-Gap Bulk Solitons & Homoclinic-Snaking Detachment, $`L_x = 14, 20`$)**: In Model IIa ($`u=-1.0, g=-1.5, W=1.2`$, $`C_{\mathrm{lin}} = C_{\mathrm{NL}} = -1`$), adaptive pseudo-arclength continuation traces an in-gap double $`E`$-fold, a $`k_y`$-fold, and homoclinic-snaking detachment across $`\partial\Omega_{\mathrm{left}}`$ into a coexisting in-gap bulk soliton at $E = +0.8688$ ($`L_x=14`$) / $+0.8718$ ($`L_x=20`$), so the **traced branch** stops at $`E_{\max} = +0.88205`$ / $`+0.88697 < +1.0`$ and does not reach $`(0.89, 1.00)`$ (full degree $`d_{\mathrm{left}}(E)`$ over all solutions in $`\Omega_{\mathrm{left}}`$ is not computed, Block 6).
3. **Part C — Real-Space Sufficiency & Obstruction Criteria (`proof.md` §5)**:
   - **Theorem 4A (Spectral-Localizer Collar + Quantitative Fréchet Back-Action Bound)**: Evaluating $`C^{\mathrm{L}}_{(x,y,E)}`$ on a bulk collar filters an exact 2D in-gap bulk soliton (which closes the PBC global gap to $`8.15\times 10^{-16}`$), matches disordered cylinder flux spectral flow $\mathrm{SF} = +1$, and proves quantitative persistence under $`\epsilon(\|\delta H\| + 2 L_V \Gamma_{\mathrm{bg}}\|\delta H\Psi_{\mathrm{bg}}\|) < \mu_0`$ (Block 7).
   - **Theorem 4B (Coupled Real-Space Sufficiency & Codimension-1 Fold Obstruction Criterion)**: Proves **sufficient** persistence conditions under small allowed $`U(1)`$-equivariant perturbations via uniform Fréchet transversality $`\sigma_{\min}(J_E) \ge \gamma_{\mathrm{NL}} > 0`$ (Kantorovich threshold $`\epsilon_* = \gamma_{\mathrm{NL}}^2 / (2 L_2 M_\delta)`$) and nonzero oriented real-space boundary degree $`d_{\mathrm{edge}}(E) \ne 0`$, together with a codimension-1 fold annihilation obstruction (Blocks 6 & 8).

## Package Contents

- [`proof.md`](proof.md): Self-contained proofs (Theorems 1, 2, 3.1, 3.2, 4A, 4B; Lemma 2.1), Heuristic Illustration 2.1, Numerical Findings 3.3–3.4, and verification summary table.
- [`verify_all.py`](verify_all.py): Standalone 8-block Python/NumPy/SciPy verification script (all blocks PASS under `python3 -I -W error` with machine-precision residuals).
- [`verification_output.txt`](verification_output.txt): Exact unedited stdout of `python3 -I -W error verify_all.py`.
- [`log.md`](log.md): Investigation, debugging, and mathematical audit log.
- [`sources.md`](sources.md): Directly opened and verified literature sources.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver session trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums for all tracked files.

## Reproducing the Verification

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -W error verify_all.py
```
