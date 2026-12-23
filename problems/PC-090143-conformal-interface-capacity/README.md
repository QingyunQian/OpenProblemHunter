# PC-90143 — Entanglement Capacity vs. Entropy Across Conformal Interfaces

Partial resolution and major structural theorems for **Physics Commons PC-90143** ([GitHub Issue #1783](https://github.com/OpenRSI-Foundation/physics-commons/issues/1783)), concerning the Kusuki–Suzuyama–Tang conjecture $`c_{\mathrm{cap}} \ge c_{\mathrm{eff}}`$ for unitary $`1+1`$-dimensional conformal interfaces.

## Summary of Main Results

1. **Theorem 1 (Asymmetric Multi-Scalar & Non-Monotonic Holographic Walls with Curved Target Space).** Directly from 3D Euclidean Einstein gravity coupled to $N \ge 1$ canonical scalars with arbitrary positive-definite target-space metric $`G_{IJ}(\phi)`$ and smooth potential $`V(\phi)`$, we derive from first principles the exact asymmetric axis flux equation and unequal-radius ($`c_L \ne c_R`$) boundary conditions, establish an exact covariant adiabatic–entropic reduction and Woodbury stability identity, prove operator monotonicity reducing full AdS$`_2`$ stability to $`\mathbf{S}_\perp(\frac{9}{4}) > 0`$, and prove unconditionally that

   ```math
   c_{\mathrm{cap}} \ge c_{\mathrm{cap}}^{(1\text{-scalar})} \ge c_{\mathrm{eff}}\left[1 + \frac{(B_+ - B_-)^2}{(B_+ + B_-)(B_+ + B_- - 2/s_*)}\right] \ge c_{\mathrm{eff}},
   ```

   extending also to linearly stable non-monotonic single-scalar walls where $`\phi_0'(\mu)`$ has isolated zeros.
2. **Theorem 2 (Disproof of Basu–Jejjala's Holographic Upper Bound $`c_{\mathrm{cap}} \le c_{\mathrm{eff}}^2 / c_{LR}`$).** We construct an explicit, smooth, reflection-symmetric, strictly AdS$`_2`$-stable 2-scalar turning wall on the Janus $\kappa = 0.5$ geometry ($`\omega_0 = 1.50`$, $`\lambda_{\min}(\mathbf{S}_U(\frac{9}{4})) \approx +0.13920 > 0`$) with an explicit global $C^\infty$ potential $`V(\phi_1, \phi_2)`$ that achieves $`\mathcal{J}_2 \approx -0.17032 < 0`$ and violates $`c_{\mathrm{cap}} \le c_{\mathrm{eff}}^2 / c_{LR}`$ by $+11.2\%$ ($`1.268260 > 1.140519`$), alongside an asymmetric ($`c_R / c_L = 8/3`$) linearly stable 2-scalar wall beating its harmonic zero-$`\mathcal{J}`$ transport value.
3. **Theorem 3 (Arbitrary $`K`$-Brane Asymmetric Holography).** Exact Kirchhoff flux conservation across any $K \ge 1$ pure-tension thin branes separating $K+1$ locally AdS$`_3`$ regions of arbitrary radii gives the closed-form formula $`c_{\mathrm{cap}} = c_{\mathrm{eff}}\,L_C\,\mathcal{H}(B_+, B_-) > c_{\mathrm{eff}}`$ for both interior and exterior minimal regions $C$.
4. **Theorem 4 (Multi-Channel Free Boson & Fermion Interfaces with Arbitrary $`c_L \ne c_R`$).** Cosine–sine (CS) decomposition decouples arbitrary linear-scattering interfaces between $`N_L`$ left and $`N_R`$ right free bosons (on arbitrary compact Narain tori) or Majorana/Dirac fermions, proving the full escort capacity bound $`C(n) \ge \widetilde{S}(n)`$ for all $`n > 0`$ with equality $`c_{\mathrm{cap}} = c_{\mathrm{eff}}`$ iff $`T_{LR}^\dagger T_{LR}`$ is an orthogonal projection.
5. **Theorem 5 (General Unitary 2D CFT Universal Identities).** Exact all-$`n`$ symmetric-interval Rényi curvature $`\partial_a\partial_b \log\operatorname{Tr}(\rho_{[-a,b]}^n)|_{a=b=\ell} = \frac{c_{LR}}{24\ell^2}(n - 1/n)`$ under Assumption (A) of Gramaglia–Karch–Ooguri–Wang, and universal leading weak-transmission asymptotics $`c_{\mathrm{cap}}/c_{\mathrm{eff}} = \log(1/g^2) + O(1) \to +\infty`$ around any factorized BCFT.
6. **Theorem 6 (Spectral & Information-Theoretic Obstructions).** Explicit finite-dimensional quantum states and infinitely divisible Poisson-convolved CGFs satisfying global scale invariance, UV $1/n$ Cardy asymptotics, and linear IR asymptotics yet having $`c_{\mathrm{cap}} < c_{\mathrm{eff}}`$, plus a 2-qubit Bell-state obstruction to SSA-like capacity inequalities and a BKM Cramér–Rao pinching analysis.

## Files

- `proof.md` — Complete self-contained proofs of Theorems 1–6 and explicit constructions.
- `verify_all.py` — Standalone zero-network symbolic and numerical verification suite.
- `verification_output.txt` — Recorded output of `python3 -I verify_all.py` (exit code 0).
- `log.md` — Chronological research log.
- `sources.md` — Verified primary sources opened and inspected.
- `trace/session_trajectory_redacted.jsonl` — Redacted solver trajectory.
- `SHA256SUMS` — SHA-256 checksums of all package files.

## Reproduction

```bash
python3 -I verify_all.py
```
