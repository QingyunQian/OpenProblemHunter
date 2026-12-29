# PC-005379 (PC-5379) — Classification and Uniqueness of Separable Toric Supersymmetric Solitons in 5D $U(1)^3$ Gauged STU Supergravity

- **Physics Commons ID**: `PC-005379` (`PC-5379`)
- **Field**: Gravitation (`gravitation`)
- **Verdict**: **NO — the previously known orthotoric and Calabi-toric constructions do *not* exhaust this class**, accompanied by a complete classification across all three separable toric Kähler classes (Product-Toric, Orthotoric, and Calabi-Toric) and four newly discovered families of smooth, causally regular, finite-energy solitons.

## Key Results

1. **Product-Toric (PT) Complete Exclusion**: No smooth, causally regular, horizonless $\mathrm{ALAdS}_5$ PT soliton exists with compact spatial boundary $S^3$ or $L(p, q)$.
2. **Orthotoric (OT) Complete Classification & Cohomogeneity-2 No-Go**: We prove exact UV rigidity ($G^{(4)} = 0$, minimal log/Laurent rigidity, STU log constraint $B_1 B_2 B_3 = 0$), derive the explicit closed-form 5-parameter unequal-charge OT STU local solution (conjectured in `2311.06124`), and prove via exact Delzant + Dirac–Misner algebraic identities $F'(\xi_0)(4+B) = -|1-\xi_0^2|(4+B)^2 < 0$ that NO cohomogeneity-2 ($B \neq 0$) OT bolt or NUT exists; the unique smooth OT bolt branch is $B = 0$ (the known 1/2-BPS Durgut–Kunduri `2111.06831` family on $L(p, 1)$).
3. **Calabi-Toric (CT) $SU(2)\times U(1)$ Rigidity & Four New Soliton Families**:
   - Global rigidity forces $G(\eta) = c(1-\eta^2)$ and excludes all $L(p, q)$ with $q \not\equiv \pm 1 \pmod p$.
   - **New Family I (Non-Ambipolar 1/4-BPS CT STU bolts for $p=1, 2$)**: Continuous 2-parameter smooth, stably causal, strictly timelike ($f > 0$, no evanescent ergosurface) 1/4-BPS solitons for round $S^3$ ($p = 1$, $\Phi_R = -\frac{1}{2}$, globally $\mathrm{AdS}_5$, resolving the open question of `2307.02466`) and round $L(2, 1)$ ($p = 2$, $\Phi_R = 0$).
   - **New Family II (Ambipolar 1/4-BPS CT STU bolts for all $p_{\rm eff} \geq 1$ & Minimal $p_{\rm eff} \geq 25$)**: Continuous 2-parameter smooth, stably causal 1/4-BPS ($J \neq 0$) solitons with a smooth evanescent ergosurface at $u = r^2 = 0$ and distinct R-symmetry flux $\Phi_R = -\frac{p_{\rm eff}+2}{2}$ for all $p_{\rm eff} \geq 1$ (including $p_{\rm eff} = 1$ round $S^3$), plus a new closed-form minimal ($X^I = 1$) ambipolar family for all $p_{\rm eff} \geq 25$ (exact integer benchmark at $p_{\rm eff} = 25$: $x = -135, q = 162, a_0 = 32670, a_1 = 352, y = -13365$; two distinct solitons for every $p_{\rm eff} \geq 26$).
   - **New Families III & IV (Non-Polynomial Squashed-Boundary CT Bolts & 3-Charge STU Squashed NUTs)**: 1-parameter minimal ($X^I = 1$) squashed-boundary bolts for all $p \geq 1$ (with two distinct bolts + 1 Cassani–Martelli NUT at identical squashed $S^3_v$ boundary data for $v^2 \in (0, 0.0228]$), 5-parameter 3-charge STU squashed bolts, and 3-parameter 3-charge STU squashed NUTs generalizing `1402.2278`.
   - **Exact Corrected BPS Charges**: $Q_I = \frac{\pi}{8 p_{\rm eff}}(q_I(q_J+q_K+2)-q_J q_K - 2 y_I + 2 y_J + 2 y_K)$, satisfying $M_{\rm AD} = 2 J/\ell + Q_1 + Q_2 + Q_3$ identically.

## Files

- `proof.md`: Complete theorem-by-theorem mathematical classification proof.
- `verify_all.py`: Independent self-contained SymPy + mpmath (45-digit) + SciPy verification suite checking every algebraic theorem, raw 5D STU Einstein–Maxwell–Chern–Simons–scalar EOMs (to $< 10^{-16}$), bolt regularity, causality, and non-polynomial ODE shooting.
- `verification_output.txt`: Full deterministic output from running `verify_all.py`.
- `log.md`: Research, derivation, and verification log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted AI session trajectory exported from the solving session transcript.
- `SHA256SUMS`: SHA-256 checksums of all tracked files.

## Reproduction

```bash
python3 verify_all.py
```

Requires Python 3.12 with `sympy`, `mpmath`, `numpy`, and `scipy`.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
