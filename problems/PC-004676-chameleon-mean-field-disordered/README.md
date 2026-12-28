# PC-004676: Mean Chameleon Field for Dilute Disordered Particle Distributions

**Problem:** Physics Commons **PC-4676** (`PC-004676`) — *Mean chameleon field for dilute disordered particle distributions* (gravitation / cosmology / scalar-tensor gravity).
**Author:** Qingyun Qian (`QingyunQian`), The Hong Kong University of Science and Technology (Guangzhou).
**Status:** Complete analytical proof and independent 3D nonlinear periodic PDE + 1D Wigner–Seitz numerical verification.

## Summary of Main Results

For $N$ disjoint spherical particles of radius $R$ and constant internal density $\rho_p$ in a periodic box $D = \mathbb{T}_L^3$ (volume fraction $f_V = N\frac{4}{3}\pi R^3/L^3 \ll 1$, mean spacing $d = (L^3/N)^{1/3}$, $\tilde{R} = R/d$) solving the static inverse-power chameleon equation $\nabla^2\phi = -n\Lambda^{4+n}\phi^{-(n+1)} + \beta\rho(\mathbf{x})/M_{\mathrm{Pl}}$ ($n > 0$), we determine and bound $\delta_\phi \equiv \langle\phi\rangle / \phi_{\min}(\langle\rho\rangle)$ across all screening regimes and spatial configurations:

1. **Universal strict convexity bound (Theorem 1):** $\delta_\phi > 1$ for every nonconstant $\rho \ge 0$, every $N \ge 1$, every configuration, and every $n > 0$, with exact two-sided Taylor–Jensen variance bounds and a complementary dual variational principle.
2. **Configuration-dependent rigorous two-sided bounds (Theorems 2, 2b, 3):** Explicit subsolution lower bounds $\delta_\phi^{\mathrm{LB}}$ (capacitance-weighted periodic Green's function + void-ball subsolution) and unified concentric-source supersolution upper bounds $\delta_\phi^{\mathrm{UB}}$ valid non-perturbatively across all regimes, bracketing $\delta_\phi$ within the universal $\mathcal{O}(1)$ factor $\frac{n+2}{(n+1)^{(n+1)/(n+2)}} \in (1, 1.89]$ ($n \ge 1$) throughout the screened regime.
3. **Unscreened $S(\mathbf{k})$ theory & parametric disorder amplification (Theorem 4):** Exact expansion $\delta_\phi - 1 = \frac{n+2}{2(n+1)^2 N}\sum_{\mathbf{k}\neq\mathbf{0}} \left(\frac{\kappa^2}{k^2+\kappa^2}\right)^2 W(kR)^2 S(\mathbf{k}) + \mathcal{O}(\eta_{\mathrm{macro}}^{-3})$ ($\kappa = m_{\mathrm{bg}} d$), proving that disordered non-hyperuniform fluids ($S(0) > 0$) scale as $\frac{n+2}{16\pi(n+1)^2}S(0)\,\kappa^3$, parametrically larger by $\mathcal{O}(S(0)/\kappa) \gg 1$ than periodic crystals ($\propto \kappa^4$).
4. **All-regime Yukawa-capacitance effective medium theory & $g_2(r)/S(k)$ closure (Framework 5 & Theorem 5b):** Couples all $N$ spheres via the exact periodic Yukawa matrix $K_{ij}(m_{\mathrm{vac}}, R)$ with emergent $\tilde{\lambda}$-independent vacuum mass $m_{\mathrm{vac}} d = \sqrt{\frac{4\pi(n+1)\tilde{R}}{1-f_V}}$. Reproduces all periodic cubic-lattice benchmarks of Uzan & Lévy (`arXiv:2505.03909`) to $< 1\%$ (resolving their $+10\%$ to $+45\%$ overshoot at $\tilde{R} = 0.1, 0.3$ via the exact Madelung constant $\xi_{\mathrm{SC}} = 2.837297479485$), proves the geometric ordering $\delta_\phi^{\mathrm{Cubic}} < \delta_\phi^{\mathrm{RSA\text{-}fluid}} < \delta_\phi^{\mathrm{Dimers}} < \delta_\phi^{\mathrm{Cluster}}$, and matches 56 independent 3D nonlinear PDE solves to within $0.06\%$–$2.9\%$ (Pearson $r = 0.991$ across $N=27$ random realizations).
5. **Sharp criterion for $\delta_\phi \approx 1$ (Theorem 6):** $\delta_\phi - 1 \ll 1$ if and only if both single-particle unscreenedness ($\eta_{\mathrm{macro}} \gg 1$) and absence of collective cluster/disorder screening ($\varepsilon_{\mathrm{bg}}^{-1}\max\Psi_{\mathrm{ext}} \ll 1$ and $\operatorname{Var}(\delta u_1) \ll 1$) hold.

## Directory Contents

- [`proof.md`](proof.md): Complete self-contained proofs of Theorems 1–6, Proposition 1.1, and Framework 5.
- [`verify_all.py`](verify_all.py): Self-contained 3D periodic MG-PCG + Damped Newton nonlinear PDE solver, 1D Wigner–Seitz finite-volume solver, Ewald Yukawa-capacitance effective medium, $S(\mathbf{k})$ evaluator, and exact continuum bound verifier (6 suites, 56 3D PDE solves, 18 1D BVP solves).
- [`verification_output.txt`](verification_output.txt): Exact unedited stdout of `verify_all.py` passing all 6 suites.
- [`log.md`](log.md): Chronological research and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory exported directly from the solver transcript.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums for all tracked files in this directory.

## Reproducibility

```bash
python3 verify_all.py --workers 16
```

Requires only Python 3.10+, NumPy, and SciPy.
