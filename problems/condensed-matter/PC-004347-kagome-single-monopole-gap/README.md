# PC-004347: Thermodynamic Variational Gap of a Projected Kagome Single Monopole

- **Physics Commons ID**: `PC-004347` (`PC-4347`, https://openrsi.foundation/openrsi-physics/#commons/p/PC-4347)
- **Field**: Condensed matter — Quantum magnetism (`conjecture`)
- **Primary Source**: S. Budaraju, Y. Iqbal, F. Becca, and D. Poilblanc, *Piercing the Dirac spin liquid: From a single monopole to chiral states*, Phys. Rev. B **108**, L201116 (2023), https://arxiv.org/abs/2307.01149

## Summary of Result

We investigate whether the normalized Gutzwiller-projected single-monopole variational gap $\Delta E(L, N_f)$ of the kagome nearest-neighbor antiferromagnetic $SU(N_f)$ exchange model
$$H = J \sum_{\langle ij\rangle}\sum_{a,b=1}^{N_f} c^\dagger_{i,a} c_{i,b} c^\dagger_{j,b} c_{j,a} \qquad (J > 0)$$
on $3L^2$-site tori (even $L$, closed-shell $(P, AP)$ spinon boundary twists, exact $N_f/2$-fermions-per-site Gutzwiller projection) vanishes as $L \to \infty$ at fixed $N_f \in \{8, 10, 12\}$.

**Verdict: Yes — $\Delta E(L, N_f) \to 0$ as $L \to \infty$ for each of $N_f = 8, 10, 12$** (established by exact large-$N_f$ saddle-point and one-loop $1/N_f$ Gutzwiller theory together with converged multi-size exact Gutzwiller variational Monte Carlo across $L = 4, 6, 8, 10, 12, 14$; an unconditional non-perturbative bound on higher-order $O(1/N_f^2)$ Gutzwiller terms uniformly in $L \to \infty$ at fixed finite $N_f$ remains an open analytic problem).

### Key Contributions

1. **Exact $N_f \to \infty$ Gutzwiller Saddle-Point Theorem**: Using the exact Lagrange-multiplier representation of $\mathcal{P}_G$, we prove that $\lim_{N_f \to \infty} \Delta E(L, N_f)/N_f^2 = \Delta e^*(L) \neq \Delta e_0(L)$, where $\Delta e^*(L)$ is evaluated at the unique density-balanced projector $P^*$ ($P^*_{ii} = 1/2$ on every site). Across $L = 4\text{--}18$, $\Delta e^*(L) - \Delta e_0(L) = 0.1846/L^2 + O(L^{-4}) \to 0$, quantitatively explaining why large-$N_f$ projected curves in Fig. S2 of arXiv:2307.01149 collapse systematically above the naive unprojected curve $\Delta e_0(L)$.
2. **Exact Continuum Dirac Limit & Origin of Negative $1/L^2$ Concavity**: We prove that the $[\pi, 0]$ kagome band structure has two isotropic Dirac cones with exact Fermi velocity $v_F = 1/\sqrt{2}$ at $E_D = \sqrt{3}-1$, derive the exact leading coefficient
   $$c_1^{(0)} = \bar{\chi}\!\left[-2v_F\sqrt{\frac{8\pi}{\sqrt{3}}}\,\zeta\!\left(-\frac{1}{2}\right) + 2v_F Z_{\triangle}\!\left(-\frac{1}{2}; \Big(0,\frac{1}{2}\Big)\right)\right] = 0.32728879\ldots$$
   ($\bar{\chi} = 0.22138428\ldots$), and establish the exact algebraic identity $\Delta e_0(L) = \bar{\chi}\,\Delta E_{\rm sp}(L) - \Delta\big(\sum_{\langle ij\rangle}|\delta P_{ij}|^2\big)$, showing that the strictly negative bond-variance term produces the $-0.80/L^2$ concavity.
3. **Exact One-Loop $O(1/N_f)$ Gutzwiller Fluctuation + Cubic-Tadpole Expansion**: Computing the deterministic Gaussian fluctuation and non-bipartite cubic-tadpole correction $\Delta e_1^*(L)$ across $L = 4\text{--}16$ yields $\Delta e_1^*(L) \simeq 0.160/L + 0.62/L^2 \to 0$. The resulting zero-parameter expansion $\Delta E_{\rm 1\text{-}loop}(L, N_f) = N_f^2[\Delta e^*(L) + \Delta e_1^*(L)/N_f]$ matches exact VMC across all 18 production points ($L = 4\text{--}14$, $N_f = 8, 10, 12$) with zero-parameter $\chi^2 = 20.78/18$ ($\chi^2/\text{dof} = 1.15$, symmetry-pooled) and $19.90/18$ ($\chi^2/\text{dof} = 1.11$, literal $\min(\text{M0}, \text{M1})$)—with constant-fitted residual $\chi^2 = 18.09/15$ (sym) and $16.67/15$ (min)—and reproduces the spurious positive linear-fit intercepts ($+0.26, +0.42, +0.61$) observed over $L \in [6, 16]$ in Fig. S1 of arXiv:2307.01149.
4. **Independent Exact Gutzwiller VMC (117 Runs)**: Verified against exact enumeration at $L=2, N_f=2$ (all states within $0.65\sigma$ in live replay), against the $S=1/2$ Dirac ground-state energy $e_{\rm Heis} = -0.42943(8)$ per site at $L=4$, against large-$N_f$ convergence up to $N_f=40$, and against Fig. S2 of arXiv:2307.01149 across $L=6, 8, 10, 12$.

## Contents

- `proof.md` — Complete analytical derivation, exact theorems, VMC methodology, finite-size scaling tables, and honest scope assessment.
- `vmc_sun_turbo.cpp` — Self-contained C++17/OpenMP exact Gutzwiller VMC engine and $L=2, N_f=2$ exact enumeration validator.
- `verify_all.py` — Reproducible verification script checking all fluxes, continuum Epstein-zeta formulas, saddle-point and 1-loop derivatives, live C++ ED/VMC checks, and weighted scaling fits.
- `vmc_results.json` — Raw archive of all 117 independent VMC runs.
- `verification_output.txt` — Captured output from running `verify_all.py`.
- `log.md` — Chronological research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files.
