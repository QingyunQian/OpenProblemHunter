# PC-005383 · Timelike Subregion Volume Complexity at Carrollian Null Infinity

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** Physics Commons `PC-005383` (`PC-5383`)  
**Claim:** Full solution (exact multi-layered obstruction for intrinsic $\mathscr{I}^+$ boundary data, exact flat-space timelike subregion volume from 3D pseudoentropy curves / Rindler-FSC / $\mathrm{AdS}_3$ & $\mathrm{dS}_3$ flat limits for $\Delta\phi > 0$ and its exact $\Delta\phi \to 0^+$ degeneration, plus complete 5-regime fixed-$\phi$ $\mathrm{AdS}_3 \to \mathrm{Flat}_3$ scaling classification).

## Summary of Result

For two points $p_1 = (u_1, \phi_0)$ and $p_2 = (u_2, \phi_0)$ on the **same null generator** of future null infinity $\mathscr{I}^+$ ($\Delta\phi = 0$, $\Delta u = u_2 - u_1 > 0$) in a fixed Bondi frame of 2+1D Minkowski spacetime:

1. **Exact Obstruction (Theorem 1):** No well-defined, non-degenerate, regulator-independent holographic timelike subregion volume complexity exists from these boundary data alone:
   - Only null geodesics reach $\mathscr{I}^+$, and the bulk past null hyperplanes $\mathcal{N}(p_1) = \{U = u_1\}$ and $\mathcal{N}(p_2) = \{U = u_2\}$ are strictly parallel and disjoint ($\mathcal{N}(p_1) \cap \mathcal{N}(p_2) = \emptyset$).
   - The 2D translation subgroup $H_{\mathrm{trans}} = \mathrm{span}\{P_V, P_Y\} \subset \mathrm{ISO}(2,1)$ preserves the bulk metric and the fixed Bondi frame globally ($\Omega(\phi) \equiv 1$) while fixing every point on $\phi = \phi_0$ pointwise. Its orbits are 2D null hyperplanes $U = \mathrm{const}$ with $\det g_{\mathrm{ind}} \equiv 0$, so **no bulk point or 1D curve is $H_{\mathrm{trans}}$-invariant**, and **every $H_{\mathrm{trans}}$-invariant 2D surface has zero volume**.
   - Even after fixing a bulk origin $r = 0$ and a finite cutoff cylinder $r = R$, flat geodesics have zero curvature and no turning points, leaving a 2-parameter continuous family of arbitrary bulk polygons $V(v_s, X_0) = (R - X_0)\Delta u + v_s(R - X_0)^2$.
   - Converting a 2D bulk volume ($[V] = L^2$) to a dimensionless complexity ($[G] = L^1$) lacks an intrinsic curvature scale in Minkowski spacetime.
2. **Exact Flat-Space Pseudoentropy Volume for $\Delta\phi = \delta > 0$ and $\delta \to 0^+$ Collapse (Theorem 2):**
   For $\delta \in (0, 2\pi)$, Alishahiha's 2D $\mathrm{AdS}_3$ timelike subregion bulk surface converges smoothly as $\ell \to \infty$ to the flat plane $Y = -\Delta u / (2\sin(\delta/2))$, enclosing a double wedge between the orthogonal flat-space pseudoentropy curves $\gamma_{st}$ and $\gamma_{tt}$ with exact regulated volume $V_{\Delta_I}^{\mathrm{cyl}} = \frac{1}{4}(\Delta u)^2\cot^2(\delta/2)$ (matching $\mathrm{AdS}_3 \to \mathrm{Flat}_3$, $\mathrm{dS}_3 \to \mathrm{Flat}_3$, and direct flat wedge integration), $V_{r_I}^{\mathrm{cyl}} = \frac{(\Delta u)^2\cos(\delta/2)}{4\sin^2(\delta/2)} = \frac{1}{4}L_{st}^f|L_{tt}^f|$, and $V^{\mathrm{plane}} = V_{\mathrm{FSC}} = (\Delta u)^2/\delta^2$ (matching direct Rindler Flat-Space Cosmology integration independently of $\tilde M, \tilde J$). As $\delta \to 0^+$, the plane and intersection radii escape to infinity, both modular flows collapse to the fixed-point-free null translation $P_V$, and all volumes diverge as $(\Delta u)^2/\delta^2$ with scheme-dependent $O(\delta^0)$ terms ($-\frac{1}{6}(\Delta u)^2$, $-\frac{1}{24}(\Delta u)^2$, $0$).
3. **Complete Fixed-$\phi$ Global Bondi $\mathrm{AdS}_3 \to \mathrm{Flat}_3$ Phase Diagram & Regulated $\Delta u$-Dichotomy (Theorems 3–5):**
   Solving $V_{\mathrm{AdS}_3}(R, \Delta u, \ell)$ in exact closed form across both sides of the turning point $r_t = \ell\cot(\Delta u/(2\ell))$ yields five distinct $\ell \to \infty$ scaling regimes ($V \to 0$ at fixed $R$, $V \to \frac{1}{4}\kappa^2(\Delta u)^2$ at $R = \kappa\ell$, $V \sim \frac{1}{4}(\Delta u)^2\ell^{2(\alpha-1)}$ at $R = \ell^\alpha$, $V \sim \ell^2 f(\lambda)$ at $R = \lambda\ell^2/\Delta u$, and $V = R\,\Delta u + O(\ell^4/(R\Delta u))$ at $R = \ell^2/\epsilon$). Together with the flat Bondi cylinder antipodal/orthogonal prescription ($V_{\mathrm{cyl}} = R\,\Delta u$, shifting by $\frac{v_0}{2}\Delta u$ under $P_V$) and the $\mathrm{dS}_3$ stretched-horizon flat limit ($V_{\mathrm{dS}_3} = L^2\ln\frac{2R+\Delta u}{2R-\Delta u} - R\,\Delta u - \frac{R(\Delta u)^3}{3(4R^2-(\Delta u)^2)} + O(L^{-1})$), this establishes a sharp dichotomy between quadratic ($\propto (\Delta u)^2$) and linear ($\propto R\,\Delta u$) regulated dependence.

## Files

- [proof.md](proof.md) — Complete self-contained analytical proof (Theorems 1–5).
- [verify_all.py](verify_all.py) — Independent symbolic (SymPy) and 50-digit numerical (mpmath) verification suite (10 suites, 0 errors).
- [verification_output.txt](verification_output.txt) — Recorded verification log (`ALL 10 INDEPENDENT VERIFICATION SUITES PASSED (0 ERRORS)`).
- [log.md](log.md) — Chronological research and derivation log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Redacted timestamped AI working trajectory.
- [SHA256SUMS](SHA256SUMS) — SHA-256 checksums for all tracked files in this directory.

## Reproduction

```bash
python3 verify_all.py
```

Requires Python 3 with `sympy` and `mpmath`.

## License

Text and data are licensed under CC BY 4.0; code (`verify_all.py`) is licensed under Apache-2.0.
