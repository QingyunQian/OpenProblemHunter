# PC-90980: Fixed Velocity Cap Preserves the Chebyshev Exponential Rate for Hidden Magnetic Field Reversals

This folder contains a complete, self-contained affirmative proof of Physics Commons problem **PC-90980** (GitHub Issue #8791), together with an independent symbolic, arbitrary-precision, and exact-rational verification suite.

## Main Result

For every odd integer $p \ge 1$ and every velocity cap $V \ge 3/2$ (in particular $V = 2$), there exist admissible clouds $\mu_p, \nu_p$ supported in the triangle $|v| \le B + 1/2 \le 3/2$, $B \in [-1/2, 1]$ with $\mu_p(B \ge 0) = 1$, $\mu_p \sim_p \nu_p$, and
$$H_p(V) \ge \nu_p(B \le -1/2) = \nu_p\bigl(\{(0, -1/2)\}\bigr) \ge \frac{2}{1 + 1200\, p^4 (p + 1)^{3/2}\, T_p(2)}.$$
Combined with the velocity-blind Chebyshev upper bound $H_p(V) \le \frac{2}{1 + T_p(2)}$, this proves the full limit (stronger than the posed $\limsup$):
$$\lim_{\substack{p\to\infty\\ p\ \text{odd}}} H_p(V)^{1/p} = 2 - \sqrt{3} \qquad \text{for every } V \ge \frac{3}{2},$$
while $H_p(V) = 0$ for every $0 \le V < 1/2$.

## File Inventory

- `proof.md`: Complete, self-contained mathematical proof (Theorem 1, Proposition 1, and Lemmas 1–6).
- `verify_all.py`: Deterministic verification script checking the exact $p = 1$ analytic witness, all analytical identities and constants in Lemmas 2–6 to high precision (`sympy` and `mpmath`), and exact rational finite-lattice $q$-binomial witnesses up to $p = 11$ (plus exact single-node TV through $p = 15$).
- `verification_output.txt`: Verbatim output from running `python3 verify_all.py`.
- `log.md`: Concise research log of the discovery and verification process.
- `trace/session_trajectory_redacted.jsonl`: Strictly redacted technical records of the solution session.
- `SHA256SUMS`: SHA-256 checksums of all committed files in this problem folder.

## Reproduction

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
