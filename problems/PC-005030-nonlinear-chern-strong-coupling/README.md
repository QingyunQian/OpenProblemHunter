# PC-005030: Topological Classification and Bulk–Boundary Correspondence of Two-Dimensional Nonlinear Chern Insulators Beyond Linear-Coupling Strength

Complete analytical and numerical resolution of Physics Commons open problem **PC-005030** (*Topological classification and bulk-boundary correspondence of two-dimensional nonlinear Chern insulators beyond linear-coupling strength*).

## Main Results

1. **Part A — When $C_{\mathrm{NL}}(w)$ Still Predicts Strip Boundary Spectral Flow at $|g|w \gtrsim t$ (`proof.md` §3)**:
   - **Theorem 1 (Frozen-Background / Probe Level)**: Holds for arbitrarily large $|g|w$ iff $\Psi_{\mathrm{bg}}$ is a periodic Bloch state with gapped $H_{\mathrm{eff}}[\Psi_{\mathrm{bg}}]$ at $E_0$, compact strip–bulk difference, and $C_{\mathrm{eff}}(\Psi_{\mathrm{bg}}; E_0) = C_{\mathrm{NL}}(w)$ (automatic for branch-uniform nonlinearities such as Models I, IIb, and I-sat).
   - **Theorem 2 & Corollary 2.1 (Self-Consistent Strip NLEP — Exact Brouwer Degree Homotopy)**: Casting the fixed-energy $U(1)$-equivariant strip NLEP as a square $(2N+2)\times(2N+2)$ real map $\mathcal{F}_{E_0}$ with auxiliary Hermitian multiplier $\mu$ and global phase-orthogonality gauge (Lemma 2.1), homotopy invariance along the spatial-fluctuation path from the bulk-shifted reference $H_{\mathrm{ref}} = H_0 + V_{\mathrm{bulk}}(w)$ proves $d_{\mathrm{left}}(E_0) = \pm C_{\mathrm{NL}}(w)$ whenever $\partial\Omega_{\mathrm{left}}$ remains solution-free—verified at $|g_{\mathrm{sat}}| = 1.8 > t = 1$ with $C_{\mathrm{lin}} = 0, C_{\mathrm{NL}} = -1$ (Block 3).
2. **Part B — Four Exact Failure Mechanisms of $C_{\mathrm{NL}}(w)$ at $|g|w \gtrsim t$ (`proof.md` §4)**:
   - **Theorem 3.1 (Failure F1 — Orbital-Selective State Selectivity & Swallowtail Loops)**: In Hamiltonian uniform Kerr QWZ (Model IIa, $u=-1.5, g=-1.5, w=1.0$, exact swallowtail threshold $|g|w_{\mathrm{sw}} = \sqrt{3}$), a single smooth Bloch branch has $C_{\mathrm{NL}} = -1$ yet $\Psi_{(0,0)}$ gives $C_{\mathrm{eff}} = -1$ while $\Psi_{(\pi,\pi)}$ gives $C_{\mathrm{eff}} = 0$ (Block 2).
   - **Theorem 3.2 (Failure F2 — Compact-Tail Obstruction, Exponential Continuum Blow-Up, & Exact Period-Doubling Cascade at $|g_{\mathrm{eff}}|w_c = t$)**: Exact 1D discrete cubic map $y_{x+1} = (\mu(k_y) + g_{\mathrm{eff}} y_x)^2 y_x$ ($E(k_y) = \sin k_y$) on the 2D lattice for both Models I and IIb undergoes an exact flip bifurcation $F'(y_-) = 3 - 2|\mu| = -1$ precisely at $|g_{\mathrm{eff}}|w_c = t = 1$ ($|\mu|=2$) into closed-form period-2 dimerized tails/in-gap bulk states ($|\mu| \in (2, \sqrt{5})$) and exact finite-width compact edge modes for $|\mu| \ge 3\sqrt{3}/2$ (Block 4).
   - **Theorem 3.3 (Failure F3 — Self-Trapping False Positive)**: Model I ($u=-2.5, g=1.0, W=2.5$) has $C_{\mathrm{lin}} = C_{\mathrm{NL}}(w_{\mathrm{avg}}) = 0$, yet a self-induced boundary domain wall sustains a persistent gap-crossing chiral edge branch (Block 5).
   - **Theorem 3.4 (Failure F4 — Coexisting In-Gap Bulk Solitons & Homoclinic-Snaking Degree Escape)**: In Model IIa ($u=-1.0, g=-1.5, W=1.2$, $C_{\mathrm{lin}} = C_{\mathrm{NL}} = -1$), adaptive pseudo-arclength continuation traces an in-gap double $E$-fold, a $k_y$-fold, and homoclinic-snaking detachment across $\partial\Omega_{\mathrm{left}}$ into a coexisting in-gap bulk soliton at $E = +0.8688 < +1.0$ ($E_{\max} = +0.88205$), dropping $d_{\mathrm{left}}(E)$ to $0$ strictly inside the gap $[-1, +1]$ (Block 6).
3. **Part C — Sharp Real-Space Replacement Criteria (`proof.md` §5)**:
   - **Theorem 4A (Spectral-Localizer Collar + Quantitative Fréchet Back-Action Bound)**: Evaluating $C^{\mathrm{L}}_{(x,y,E)}$ on a bulk collar filters an exact 2D in-gap bulk soliton (which closes the PBC global gap to $8.15\times 10^{-16}$), matches disordered cylinder flux spectral flow $\mathrm{SF} = +1$, and proves quantitative persistence under $\epsilon(\|\delta H\| + 2 L_V \Gamma_{\mathrm{bg}}\|\delta H\Psi_{\mathrm{bg}}\|) < \mu_0$ (Block 7).
   - **Theorem 4B (Coupled Real-Space Degree & Fréchet-Transversality Persistence Criterion)**: Proves no bulk-only invariant can be necessary and sufficient at $|g|w \gtrsim t$, and establishes sharp persistence under all sufficiently small allowed $U(1)$-equivariant perturbations via $\sigma_{\min}(J_E) \ge \gamma_{\mathrm{NL}} > 0$ (Kantorovich threshold $\epsilon_* = \gamma_{\mathrm{NL}}^2 / (2 L_2 M_\delta)$) and nonzero oriented real-space boundary degree $d_{\mathrm{edge}}(E) \ne 0$, with codimension-1 fold annihilation sharpness (Blocks 6 & 8).

## Package Contents

- [`proof.md`](proof.md): Complete self-contained proofs (Theorems 1, 2, 3.1–3.4, 4A, 4B; Lemma 2.1; Corollary 2.1) and verification summary table.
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
