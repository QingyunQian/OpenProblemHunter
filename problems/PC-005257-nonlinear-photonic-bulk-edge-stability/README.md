# PC-005257: Partial Bulk–Edge Correspondence and Boundary Stability Characterization for Nonlinearity-Induced Photonic Phases

**Claim (`partial result`):** Partial resolution of Physics Commons open problem **PC-005257** (*Bulk–edge correspondence and boundary stability for nonlinearity-induced photonic phases*) for conservative, finite-range, $`U(1)`$-symmetric Hamiltonian photonic lattices $`\mathfrak{L}_{\mathrm{phot}}`$ in $d \in \{1, 2\}$.

Why this is a partial resolution:
- Rigorous bulk–edge correspondence (Theorems 2 and 2') requires Krein definiteness ($`\mathcal{H}_{\mathrm{BdG},B} \succeq 0`$ and $`\mathcal{H}_{\mathrm{BdG},E} \succeq 0`$) on a positive-frequency gap $`I_{\mathrm{gap}} \subset (0, \infty)`$.
- When either Hessian is indefinite (Theorem 4 Regime B), bulk data alone are provably insufficient; Theorem 4 lists the additional non-bulk boundary and spectral data that must be computed directly rather than deriving stability from bulk data alone.
- Theorem 3 and Corollary 6.1 (Hamilton–Krein instability index and nonlinear orbital Lyapunov stability modulo $`U(1)`$) are proved for **finite lattices and finite-width periodic strips** (not infinite half-spaces hosting extended bulk states with $N = \infty$, $`\Phi_0 \notin \ell^2`$, and $`0 \in \sigma_{\mathrm{ess}}(\mathcal{H})`$).
- Non-conservative / non-Hamiltonian photonic lattices are outside $`\mathfrak{L}_{\mathrm{phot}}`$.

## Main Results

1. **Class of Lattices and Stationary States (`proof.md` §2)**: Conservative, finite-range, $`U(1)`$-symmetric Hamiltonian photonic coupled-mode lattices $`\mathfrak{L}_{\mathrm{phot}}`$ in $d \in \{1, 2\}$ with local energy density $`\mathcal{U}_x \in C^3`$ (covering on-site Kerr self-/cross-phase modulation, saturable indices, and Kerr-modulated couplers), together with arbitrary bounded (possibly spatially non-uniform, modulated, or disordered) bulk stationary states $`\psi_{*,B}`$ and bulk-asymptotic half-space stationary states $`\psi_{*,E}`$.
2. **Three Failure Mechanisms of Naive Uniform-Intensity Nonlinear Bloch Invariants (`proof.md` §3)**:
   - *Linearization mismatch* (Proposition 3.1): Analytical proof and verification of a triple separation $`C(H_{\mathrm{NL}}) \neq C(A) \neq C_{\mathrm{Krein}}(\mathcal{L}_{\mathrm{BdG}})`$ in a purely on-site repulsive Kerr–QWZ lattice with trivial linear limit ($`m_0 = 2.5`$).
   - *Boundary relaxation non-uniqueness & saddle-node failure*: Explicit coexistence of dynamically stable ($`n_- = 0`$) and Krein-unstable ($`n_- = 2, \mathrm{Im}\,\omega = 0.0427`$) bulk-asymptotic boundary-relaxed branches in a defect-free open chain ($`V_{\mathrm{edge}} = 0`$), plus fold disappearance at $`g_{\mathrm{edge}}^* = -1.582446`$.
   - *Krein / modulational instability*: Boundary-localized negative Hessian directions destroy stability even when the bulk Hessian is positive semidefinite and topologically nontrivial.
3. **Boundary Continuation and Real-Space Symplectic/Krein Bulk–Edge Theorems (`proof.md` §4–§5)**:
   - **Theorem 1**: Weighted-space ($`\ell^2_\eta`$) existence and exponential bulk relaxation $`|\psi_{*,E}(x) - \psi_{*,B}(x)| \le C e^{-\kappa x_1}`$ via exact Combes–Thomas resolvent decay (Lemma 4.1).
   - **Theorem 2**: Real-space 2D Krein–Chern / Krein–Bott bulk–edge correspondence in any positive-frequency bulk BdG gap $`I_{\mathrm{gap}} \subset (0, \infty)`$ under $`\mathcal{H}_{\mathrm{BdG},B} \succeq 0`$ and $`\mathcal{H}_{\mathrm{BdG},E} \succeq 0`$, rigorously overcoming the universal $`U(1)`$ Goldstone zero-mode obstruction $`0 \in \sigma(\mathcal{H}_{\mathrm{BdG}})`$ via Jacobson spectral equivalence, Toeplitz C$`^*`$-quotient continuity of $\sqrt{\cdot}$, and $`\varepsilon`$-regularization.
   - **Theorem 2'**: 1D inversion-protected Krein–Zak / real-space Krein–Resta bulk–edge correspondence (plus structural proof that unshifted chiral symmetry around $\omega = 0$ forces an indefinite Hessian).
4. **Finite-Lattice / Periodic-Strip Stability Criterion & Indefinite-Regime Data Classification (`proof.md` §6)**:
   - **Theorem 3 & Corollary 6.1**: Self-contained proof of $`k_r + 2k_c + 2k_i^- = n_-(\mathcal{H}_{\mathrm{BdG},E}) - n_0^-`$ and its fixed-$`k_\parallel`$ Krein–Pontryagin counterpart on **finite lattices and finite-width periodic strips**, yielding nonlinear orbital Lyapunov stability modulo $`U(1)`$ when $`n_-(\mathcal{H}_{\mathrm{BdG},E}) = n_0^-`$ (with Remark 6.1 explaining why infinite half-spaces with extended backgrounds fail $`N < \infty`$, $dN/d\mu$, and $`\Phi_0 \in \ell^2`$).
   - **Theorem 4**: Classification of the Krein-definite sufficient conditions (Regime A) and the additional non-bulk boundary/spectral data that must be computed directly in the indefinite regime (Regime B).
5. **Advances Beyond Peano & Schulz-Baldes (2018) and Known Hamilton–Krein Theory (`proof.md` §1.1)**:
   - Beyond Peano & Schulz-Baldes (2018, `arXiv:1708.08798`, Theorem 6 requiring $`\mathcal{H} > 0`$), we resolve the universal autonomous $`U(1)`$ Goldstone zero-mode obstruction $`0 \in \sigma(\mathcal{H}_{\mathrm{BdG}})`$ for $\mathcal{H} \succeq 0$, link nonlinear boundary relaxation to the Toeplitz edge ideal $\mathcal{E}$ via the gapped Higgs Hessian $`L_+ = A + B`$, prove the analytical triple separation $`C(H_{\mathrm{NL}}) \neq C(A) \neq C_{\mathrm{Krein}}`$ in purely on-site repulsive Kerr–QWZ, establish the 1D Krein–Zak / Krein–Resta correspondence on modulated states, and verify all regimes + defect-free coexisting-branch / Krein-instability counterexamples via full 1D/2D nonlinear RK4 PDE simulations.

## Package Contents

- [`proof.md`](proof.md): Complete self-contained proofs (Lemmas 4.1, 5.1–5.3; Proposition 3.1; Theorems 1, 2, 2', 3, 4; Corollary 6.1) and quantitative verification tables.
- [`verify_all.py`](verify_all.py): Standalone Python/NumPy/SciPy verification script implementing all 8 test suites (1D Kerr–SSH bulk/modulated/open-chain/RK4/failures and 2D Kerr–QWZ triple separation, disordered Krein–Bott index, relaxed ribbon spectral flow, 2D nonlinear RK4 chiral wavepacket propagation, and 2D boundary-induced Krein instability).
- [`verification_output.txt`](verification_output.txt): Exact unedited stdout of `python3 -I -W error verify_all.py` (all 8 suites PASS, exit code 0).
- [`log.md`](log.md): Investigation, bug-catch, and mathematical audit log.
- [`sources.md`](sources.md): List of directly opened and verified primary and supporting literature sources.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver session trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums for all tracked files.

## Reproducing the Verification

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -W error verify_all.py
```
