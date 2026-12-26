# PC-91002: Uniform Rotation Achieves the Sharp Mean-Square Threshold for Dynamic Stabilization of a Repulsive Quadratic Trap

**Verdict:** **PROVED** — $P(k) = P_{\mathrm{all}}(k) = k$ for every $0 < k < 1/4$, with uniform rotation $q(t) = \sqrt{k}\,e^{\pm i t + i\theta}$ as the unique minimizing waveform in $L^2_{\mathrm{per}}([0, 2\pi], \mathbb{C})$.

## Summary

Fix $0 < k < 1/4$ and consider a unit-mass particle $z(t) = X(t) + iY(t)$ in a repulsive quadratic trap with zero-mean periodic quadrupole drive:
$$
z''(t) = k z(t) - q(t)\overline{z(t)}, \qquad q \in L^2_{\mathrm{per}}([0, 2\pi], \mathbb{C}), \qquad \langle q \rangle = 0.
$$
Let $P(k)$ be the infimum of $\langle |q|^2 \rangle$ over zero-mean drives admitting at least one nonzero trajectory bounded on $\mathbb{R}$, and $P_{\mathrm{all}}(k)$ the infimum over drives keeping every trajectory bounded on $\mathbb{R}$.

We prove that for every $0 < k \le 1/4$, every $0 \le \nu \le 1/2$, and all $u, v \in H^1_{\mathrm{per}}([0, 2\pi], \mathbb{C})$,
$$
k\big(\langle |u\bar v|^2 \rangle - |\langle u\bar v \rangle|^2\big) \;\le\; E_\nu(u)\,E_\nu(v), \qquad E_\nu(u) = \langle |(-i\partial_t + \nu)u|^2 + k|u|^2 \rangle,
$$
with equality for nonzero $u, v$ if and only if $\nu = (1 - \sqrt{1 - 4k})/2$ and either $(u, v) = (c_1, c_2 e^{-it})$ or $(c_1 e^{-it}, c_2)$. Together with a complete self-contained Carathéodory ODE / Bloch-fiber reduction and the rotating-drive upper bound, this resolves PC-91002 affirmatively: $P(k) = P_{\mathrm{all}}(k) = k$ for every $0 < k < 1/4$, and uniform rotation $q(t) = \sqrt{k}\,e^{\pm i t + i\theta}$ is the unique minimizer.

## Proof Method

Passing to nonnegative Fourier magnitudes $a_n = |u_n|, b_m = |v_m|$ and $X_{i,j} = a_i b_j$, we add three convergent families of exact rank-1 identities ($X_{i_1, j_1} X_{i_2, j_2} = X_{i_1, j_2} X_{i_2, j_1}$) targeting only the critical first-harmonic pairs $(0, -1), (-1, 0)$ and the single main-diagonal pair $(1, 1), (-1, -1)$, with explicit rational weights ($\alpha = 1/5$, $g_1 = 1/3$, $g_{-3} = 3$, $g_s = 1$ otherwise). Completing the squares on the main diagonal, the critical pair, and the resulting mutually disjoint cross-diagonal pairs decouples the entire infinite quadratic form into independent 1D Cauchy–Schwarz sums $S_r(k, \nu) < 1$ ($r \ge 1$). Diagonals $r \ge 4$ ($S_r < 27/64$) and $r = 3$ ($S_3 < 5107547/5417280$) are proved by elementary hand bounds; diagonals $r = 1$ and $r = 2$ are certified via exact telescoping tail bounds and exact $\mathbb{Q}[X, Y]$ positive-polynomial / rational-square certificates (with $0$ negative terms for $r = 1$, $1$ rational square for $\widetilde{W}_{1,-1}$, and $4$ rational squares for $1 - S_2^{\mathrm{upper}}$).

## Files

- `proof.md`: Complete, self-contained mathematical proof of Theorem 1 (global bilinear inequality and equality rigidity) and Theorem 2 ($P(k) = P_{\mathrm{all}}(k) = k$ and uniqueness of uniform rotation).
- `verify_all.py`: Deterministic, self-contained symbolic (SymPy) and numerical (NumPy/SciPy) verification suite checking the exact rank-1 sum-of-squares identity, all $9$ exact $\mathbb{Q}[X, Y]$ polynomial certificates and boundary slices, the elementary $r = 3$ and $r \ge 4$ bounds, the exact rotating-saddle ODE orbit and supercritical monodromy integration, and independent dense numerical cross-checks.
- `verification_output.txt`: Recorded output of `python3 verify_all.py` (all 5 parts passing in `< 5s`).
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
