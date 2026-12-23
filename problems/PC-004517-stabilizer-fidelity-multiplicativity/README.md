# PC-004517 — Refutation of Multiplicativity of Stabilizer Fidelity for Clifford Magic States

Complete, self-contained negative resolution (**Answer: No**) of Physics Commons problem **PC-004517** (*Multiplicativity of stabilizer fidelity for Clifford magic states*).

## Main Results
- **Theorem 1 (Explicit Finite-$`n`$ Refutation, all $`n \ge 74`$):** For every integer $n \ge 74$, a uniformly random cubic Boolean polynomial $`f \in \mathrm{RM}(3, n)`$ defines a diagonal third-level Clifford-hierarchy unitary $`V_f|x\rangle = (-1)^{f(x)}|x\rangle`$ whose Clifford magic state $`|V_f\rangle = V_f|+\rangle^{\otimes n}`$ satisfies $`F(|V_f\rangle) < 2^{\lfloor n/2 \rfloor - n} \le 2^{-n/2}`$ with probability $`> 1 - 2^{-16}`$ (and $`> 1 - 2^{-207} > 1 - 10^{-62}`$ at $`n = 74`$). Taking $`W = V_f`$, the $`n`$-Bell-pair stabilizer state $`|\Phi^+\rangle^{\otimes n} \in \mathrm{Stab}_{2n}`$ witnesses strict super-multiplicativity:

  ```math
  F(|V_f\rangle \otimes |V_f\rangle) \ge \left|\langle \Phi^{+\otimes n} | (|V_f\rangle \otimes |V_f\rangle)\rangle\right|^2 = 2^{-n} > F(|V_f\rangle)^2 = F(|V_f\rangle) F(|V_f\rangle).
  ```

- **Theorem 2 (Exponential Multiplicativity Gap & Corollaries, all $`n \ge 116`$):** With $`d = \lceil (10 n^2)^{1/3} \rceil + 5 < n/2`$, a uniformly random $`f \in \mathrm{RM}(3, n)`$ satisfies $`F(|V_f\rangle) < 2^{-n + d} = 2^{-n + O(n^{2/3})}`$ with probability $`> 1 - 2^{-n^2/6}`$, yielding:
  1. Exponential super-multiplicativity $`F(|V_f\rangle \otimes |V_f\rangle) / F(|V_f\rangle)^2 > 2^{n - O(n^{2/3})}`$;
  2. Failure of stabilizer alignment for almost all $`n`$-qubit cubic phase Clifford magic states ($`F_n(|V_f\rangle) = 2^{-n/2} \gg F_0(|V_f\rangle)`$), answering the open question of Bravyi et al. (*Quantum* 3, 181, 2019, Sec. 6.3, p. 41);
  3. Exponential strict sub-multiplicativity of stabilizer extent $`\xi(|V_f\rangle \otimes |V_f\rangle) / \xi(|V_f\rangle)^2 < 2^{-n + O(n^{2/3})}`$ on Clifford magic states via Bravyi et al., Proposition 2.

## Contents
- `proof.md` — Complete, self-contained proof (Lemmas 1–7 and Theorems 1–3 proved from scratch).
- `verify_all.py` — Standalone verification script (Python 3 standard library only; run with `python3 -I verify_all.py`).
- `verification_output.txt` — Exact captured stdout of `python3 -I verify_all.py` (exit code 0).
- `log.md` — Research and verification log.
- `sources.md` — List of directly opened and verified sources.
- `trace/session_trajectory_redacted.jsonl` — Redacted AI session trajectory (timestamps preserved).
- `SHA256SUMS` — SHA-256 checksums for all tracked files.

## Reproducing Verification
```bash
python3 -I verify_all.py
```
