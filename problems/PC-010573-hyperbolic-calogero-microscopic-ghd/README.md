# PC-010573: Microscopic Transport with Velocity Dressing in the Quantum Hyperbolic Calogero Model

## Summary of Solution

This package addresses **PC-010573** (*Microscopic transport with velocity dressing in the quantum hyperbolic Calogero model*):

1. **Microscopic Lax Obstruction & Operator Construction (§2)**:
   - Proves the linearity obstruction (Lemma 2.1) showing why no linear state-independent operator PDE can close nonlinear state-dependent GHD transport for arbitrary density matrices.
   - Establishes the exact quantum $1/\sinh$ Lax pair equations (Proposition 2.2), isolating the finite-$`\ell`$ linear-position velocity-dressing obstruction $\hat{\Delta}^{\mathrm{dress}}$ and the closed exponential-position Heisenberg equation, and uses the Calogero–Marchioro–Ragnisco (CMR) $1/\sinh$ determinant to construct the extensive commuting conserved charges $`\hat{Q}_n`$ with exact down-boost $`[\hat{X}_{\mathrm{CM}}, \hat{Q}_{n+1}] = i\hbar(n+1)\hat{Q}_n`$.
   - Constructs the explicit, self-adjoint, $`S_N`$-symmetric, exponentially localized microscopic density operator $`\hat{\rho}_{\mathrm{micro}}[f](x, t) = \frac{i}{\hbar}[\hat{Q}[F], \hat{\Sigma}(x, t)]`$ ($`F' = f`$) satisfying all exact global moment, $n=0,1$ marginal, and flow-generator identities for all $`N \ge 1, \hbar > 0, \nu > 1`$ (Proposition 2.4).
2. **Exact Quantum Two-Body Kernel & Bispectral Midline Positivity (§3–§4, Theorem 1)**:
   - Derives the exact quantum two-body scattering phase shift and strictly positive-definite digamma shift kernel $`\Delta x_q(\Delta\lambda) = \ell\operatorname{Re}[\psi(\nu + i\frac{\ell\Delta\lambda}{2\hbar}) - \psi(1 + i\frac{\ell\Delta\lambda}{2\hbar})] > 0`$, verifying its rational limit $`2\pi\hbar(\nu - 1)\delta(\Delta\lambda)`$ and semiclassical convergence to $`\Delta x_{\mathrm{cl}}(\Delta\lambda) = \frac{\ell}{2}\ln(1 + \frac{4mg}{(\Delta\lambda)^2})`$.
   - Proves **Theorem 1** (valid for all $`N \ge 1, \hbar > 0, \nu > 1`$): unitary Heckman–Opdam / Hallnäs–Ruijsenaars bispectral duality combined with Pauli cancellation of boundary square-root poles yields an exact positive-term midline representation for $`\langle \Psi(0) | \hat{\mathcal{E}}_{F,\tau}(x, t) | \Psi(0) \rangle`$ and an exact two-sided operator Jensen sandwich for the quenched cumulative generator $`\hat{\mathcal{F}}_{F,\tau}(x, t)`$.
3. **Rigorous Closure Regime & Fixed-$`\hbar`$ Boundary (§5–§6, Theorem 2 & Proposition 3)**:
   - **Theorem 2**: Proves rigorous closure of the nonlinear velocity-dressed GHD PDE in the joint semiclassical–Euler / non-degenerate high-energy Euler scaling regime ($`x = L\bar{x}, t = L\bar{t}, N = \lfloor \bar{n} L\rfloor, L \to \infty, \hbar L \ln(1/\hbar) \to 0`$) at arbitrary fixed finite density $`\bar{n}\ell = O(1)`$ (non-perturbative velocity dressing) without any unproven BBGKY or local-GGE assumptions, collapsing the two-sided quantum sandwich to the unique maximizer of the strictly concave GHD variational functional.
   - **Proposition 3**: Establishes unconditional classical closure ($`\hbar = 0`$) via the exact Cauchy determinant identity and Griffiths' lemma, identifies the exact dilute virial regime ($`\bar{n}\ell \ll 1`$) at fixed $`\hbar > 0`$ with the digamma kernel $`\Delta x_q`$, and proves precisely why the fixed-$`\hbar`$, finite-density ($`\bar{n}\ell = O(1)`$) non-perturbative closure remains open (Heisenberg variance lower bound and strict annealed-vs-quenched kernel separation).

## Files

- `proof.md` — Complete mathematical proof (Theorems 1–2, Lemma 2.1, Propositions 2.2, 2.4, and 3).
- `verify_all.py` — Standalone Python/NumPy/SciPy verification script (4 independent suites: quantum Lax/CMR algebra, DOP853 Schrödinger ODE scattering shift vs digamma, $N=2,3$ quantum bispectrality & midline positivity, and $N=30,60,100$ colliding two-cloud Hamiltonian evolution vs velocity-dressed GHD).
- `verification_output.txt` — Exact output from running `python3 -I -W error verify_all.py`.
- `sources.md` — Verified bibliography of all directly opened sources.
- `log.md` — Research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI solver trajectory.
- `SHA256SUMS` — SHA-256 integrity checksums for all tracked files.

## Reproduction

```bash
python3 -I -W error verify_all.py
sha256sum -c SHA256SUMS
```
