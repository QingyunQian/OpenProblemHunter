# PC-90998: Sharp Cubic Shortfall for Large-Chern Axial Nearest-Neighbor Bands

**Verdict:** **PROVED** — $\lim_{C\to\infty} C^3\left(\frac{\pi}{C} - G_C\right) = \frac{\pi^3}{24}$.

## Summary

For any finite orbital count $N \ge 2$ and any complex $N\times N$ matrices $A, B$ defining an axial nearest-neighbor square-lattice Bloch Hamiltonian without intracell terms,
$$
H(x,y) = A e^{ix} + A^\dagger e^{-ix} + B e^{iy} + B^\dagger e^{-iy}, \qquad \sup_{(x,y)\in\mathbb{T}^2}\|H(x,y)\|_{\mathrm{op}} \le 1,
$$
with a simple highest band of direct gap $g = \min_{x,y}(\lambda_1 - \lambda_2) > 0$ and absolute Chern number $C \ge 1$, let $G_C$ be the supremum of $g$ over all finite $N \ge 2$ and all such $(A,B)$ at Chern number $C$.

We prove the sharp universal lower bound $\liminf_{C\to\infty} C^3(\pi/C - G_C) \ge \pi^3/24$ uniformly over all finite orbital counts $N \ge 2$. Combined with the matching upper bound $\limsup_{C\to\infty} C^3(\pi/C - G_C) \le \pi^3/24$ realized by the normalized clock-and-shift (weak-flux Harper) construction $A = U/4, B = V/4$ of dimension $N = C$, this settles PC-90998 affirmatively: the clock-and-shift model is asymptotically optimal through cubic order.

## Files

- `proof.md`: Complete, self-contained proof of Theorem 1 ($\liminf_{C\to\infty} C^3(\pi/C - G_C) \ge \pi^3/24$) via the exact three-term optical-weight defect, torus heat-kernel Coulomb gauge, four-step global-averaged integration by parts, and Bargmann–Fock operator rigidity, together with a concise summary of the matching clock-and-shift upper bound.
- `verify_all.py`: Deterministic self-contained symbolic (SymPy) and numerical (NumPy) verification suite checking every algebraic identity, matrix inequality, torus heat-kernel splitting bound, radial-gauge rigidity convergence to $24$, and clock-and-shift / multi-orbital benchmark.
- `verification_output.txt`: Recorded output of `python3 verify_all.py` (all 5 suites passing in `< 5s`).
- `log.md`: Research and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted chronological AI trajectory for the solution session.
- `SHA256SUMS`: SHA-256 checksums of all tracked deliverables.

## Reproduction

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

## License

Text and data are released under CC BY 4.0; code is released under Apache-2.0.
