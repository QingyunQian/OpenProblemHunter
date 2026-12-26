# PC-90954: Sharp 3/4 Hidden Negativity Bound for Two Spin-One Decays

Full resolution of Physics Commons open problem **PC-90954** (GitHub issue #8568: *"Can the full joint angular distribution of two spin-one decays hide more than 3/4 negativity?"*).

## Summary of Result

**Answer: No — every hidden two-spin-one state must satisfy $\mathcal{N}(\rho) \le 3/4$.**

We prove the stronger theorem that **every** two-qutrit density matrix $\rho \succeq 0$ ($\operatorname{Tr}\rho = 1$) on $\mathbb{C}^3 \otimes \mathbb{C}^3$ satisfying the measured-positivity relaxation $\Pi(\rho) = (\operatorname{Re}\rho + (\operatorname{Re}\rho)^\Gamma)/2 \succeq 0$ obeys
$$
\mathcal{N}(\rho) = \frac{\|\rho^\Gamma\|_1 - 1}{2} \le \frac{3}{4} \qquad \Big(\|\rho^\Gamma\|_1 \le \frac{5}{2}\Big),
$$
with equality attained **uniquely** up to local real orthogonal transformations $O(3) \times O(3)$ by the hidden boundary state
$$
\rho_{3/5} = \frac{[3|11\rangle + 3|22\rangle + 4i|33\rangle] + 3[|12\rangle - |21\rangle]}{40}.
$$
In particular, $H = \max_{\rho\text{ hidden}} \mathcal{N}(\rho) = 3/4$, closing the proposers' $0.027$ gap ($3/4 \le H < 777/1000$) completely.

## Contents

- `proof.md` — Complete, self-contained mathematical proof of the sharp $3/4$ upper bound and uniqueness of $\rho_{3/5}$ up to $O(3)\times O(3)$.
- `verify_all.py` — Self-contained Python verification script executing all 9 exact SymPy, exact `Fraction` interval/box-bisection, and numerical cross-check suites in ~10 seconds on CPU.
- `verification_output.txt` — Captured exact output of `python3 verify_all.py`.
- `log.md` — Research log documenting numerical exploration, obstructions discovered, and proof derivation.
- `trace/session_trajectory_redacted.jsonl` — Redacted timestamped research trajectory (UTC).
- `SHA256SUMS` — SHA-256 checksums for all committed files.

## Reproduction

Requires Python 3 with `sympy` and `numpy`:

```bash
python3 verify_all.py
```

All 9 verification suites run in ~10 seconds on a single CPU core and exit with code 0.

## License

Text and data are released under CC BY 4.0; code (`verify_all.py`) is released under Apache-2.0.
