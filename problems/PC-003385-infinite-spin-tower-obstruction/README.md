# PC-003385: Obstruction to Higher-Point, Loop-Level, and Finite-Coupling Completions of Infinite Spin Tower Amplitudes

- **Problem**: OpenRSI Physics Commons `PC-003385`
- **Verdict**: **Disproof / No-Go** in all spacetime dimensions $d \ge 3$ under standard S-matrix locality, meromorphic tree factorization, Hilbert-space / optical-theorem unitarity, and normal threshold / vacuum stability axioms, allowing arbitrary spin-$J$ degeneracy at mass $m$.
- **Contributor**: Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([https://github.com/QingyunQian](https://github.com/QingyunQian))

## Summary of Obstructions

For both infinite spin tower ansätze $A_{su} = c m^4 / [(m^2-s)(m^2-u)]$ (planar/flavored) and $A_{stu} = c m^6 / [(m^2-s)(m^2-t)(m^2-u)]$ (crossing-symmetric, $s+t+u=0$) with $c > 0$:

1. **Exact All-$d$ Spin Spectrum**: Every active spin weight is positive, $|\tilde g_0^{(d)}|_{\mathrm{eff}} > 0$ forces a coupled massive scalar $X_0$ of mass $m$, and $\lim_{J\to\infty}(|\tilde g_J^{(d)}|_{\mathrm{eff}})^{1/J} = (1+\sqrt{2})^{-1}$.
2. **Higher-Point Tree Obstruction (Theorem 1)**: $A_5(X_0;\phi^4)$ (and pure-scalar $A_6(\phi^6)$) has a mandatory nonzero overlapping double residue on $s_{45}=s_{56}=m^2$ that continues analytically into the physical $2\to 3$ region ($s > 2m^2$, exact rational witness certified), placing a non-integrable simple pole on $S^{d-2}$ and forcing exponential spin blowup $\limsup_{J\to\infty} (\sum_{a,\lambda}|A_4^{\mathrm{tree}}(X_0\phi\to X_{J,a}^\lambda\phi)|^2)^{1/(2J)} \ge 1+\sqrt{2} \approx 2.414214$ (with growth $>1$ above the Bernstein threshold $s_{\mathrm{crit}}=(2\sqrt{2}-1)m^2$).
3. **One-Loop Optical Theorem Divergence (Theorem 2)**: Coupled-channel forward unitarity diverges identically: $\operatorname{Im} A_{\mathrm{1\text{-}loop}}(X_0\phi\to X_0\phi; t=0) = +\infty$ for $s > (2\sqrt{2}-1)m^2$.
4. **Finite-Coupling & Stability Failure (Theorem 3)**: Unitarity fails above $J_*(c) \sim \ln(1/c)/\ln(1+\sqrt{2})$; elastic widths $m\Gamma_J \ge a_J/(16\pi) \sim c m^2 J^{1/2}(3-2\sqrt{2})^J \to 0^+$ accumulate at $s = m^2$; and unsubtracted dispersion fixes $\lambda_{\mathrm{eff}} = -c < 0$.
5. **Exact Refutation of `arXiv:2606.26450` (Theorem 4)**: Calisto–Cheung's one-loop self-energy blows up as $(x-1)^{-1/2}$ at threshold (vs. unitary $O(x-1)$ vanishing) and gives tachyonic $\Gamma_2(0) < 0$, while its 4-point $\Gamma_4$ lacks $\phi+X_J$ inelastic cuts, suffers physical-sheet negative-$t$ two-massive-particle cuts ($-t > 4m^2$), and attaches spurious $\frac{1}{(m^2-t)^2}, \frac{1}{(m^2-u)^2}$ double poles to $s > 4m^2$ cuts.

## Files & Reproducibility

- [`proof.md`](proof.md) — Complete mathematical disproof and explicit physical assumptions
- [`verify_all.py`](verify_all.py) — Standalone pure Python 3 stdlib 6-stage verification suite (exact `Fraction` + 160-digit `Decimal`)
- [`verification_output.txt`](verification_output.txt) — Verbatim output (`6/6 STAGES PASSED (0 FAILURES) in 2.22s`)
- [`log.md`](log.md) — Chronological research and verification log
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Redacted verification trajectory

To reproduce locally with zero external dependencies:

```bash
python3 -IS verify_all.py
```
