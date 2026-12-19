# Two-Error-Correcting Perfect Quantum Codes over Composite Local Dimensions (`op_644f1aced78f36c9`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_644f1aced78f36c9`**: determining whether there exists any nontrivial pure Hamming-perfect two-error-correcting quantum code over a local qudit dimension $q$ having at least two distinct prime factors.

## Problem Summary

Let $q \ge 2$ and $n \ge 1$ be integers, and let $\mathcal{C} \subseteq (\mathbb{C}^q)^{\otimes n}$ be a quantum code of integer dimension $K > 1$ with orthogonal projector $P$ (neither stabilizer structure nor $K = q^k$ is assumed). Using the single-site clock/shift Weyl basis $\{X^a Z^b : 0 \le a, b \le q-1\}$ ($X|j\rangle = |j+1 \bmod q\rangle$, $Z|j\rangle = e^{2\pi i j/q}|j\rangle$), let $\mathcal{E}_2$ be the set of $n$-qudit tensor products of these operators acting nontrivially on at most two sites, of cardinality
$$V_2(n, q) := |\mathcal{E}_2| = 1 + n(q^2 - 1) + \binom{n}{2}(q^2 - 1)^2.$$
The code $\mathcal{C}$ is a **pure two-error-correcting quantum code** if $P E^\dagger F P = \delta_{E,F} P$ for all $E, F \in \mathcal{E}_2$, which implies the quantum Hamming bound $K\,V_2(n, q) \le q^n$; it is **Hamming-perfect** when $K\,V_2(n, q) = q^n$.

- **Open question:** Does there exist a non-prime-power integer $q$ (divisible by at least two distinct primes), a block length $n \ge 1$, and an integer code dimension $K > 1$ admitting a pure Hamming-perfect two-error-correcting quantum code $\mathcal{C} \subseteq (\mathbb{C}^q)^{\otimes n}$?
- **Best known results & arithmetic obstructions:**
  - *Prime-power classification (Li–Xing 2013, `IEEE Trans. Inf. Theory 59, 631–634`, `arXiv:0907.0049`):* Proves a quantum Lloyd theorem (`Theorem 7`), $K = q^k$ (`Lemma 8`), and shows that for every prime-power $q$, every nontrivial pure perfect quantum code has distance $d = 3$ ($e = 1$) with parameters $(((q^{2l}-1)/(q^2-1), q^{n-2l}, 3))_q$ (`Theorem 9`), ruling out all $e = 2$ codes over prime-power dimensions. The proof relies on $q$ being a prime power.
  - *Rains's quantum Singleton bound (`IEEE Trans. Inf. Theory 45, 1827–1832`, 1999, `Theorem 2`):* Valid for all integer $q \ge 2$, forcing $d \ge 5 \implies K \le q^{n-8}$, hence $V_2(n,q) \ge q^8$, $V_2(n,q) \mid q^n$, and $n \ge 9$ (in fact $n > \sqrt{2}\,q^2$).
  - *Diophantine transfer excluding all composite $q \le 24$ (Cazorla García 2024, `Mathematics 12, 1642`, `arXiv:2405.03347v2`):* Setting $Q = q^2$ and $M = K q^n$ transforms $K V_2(n,q) = q^n$ into the classical two-error sphere-packing equation $M B_2(n, Q) = Q^n$. `Lemma 3.1` and `Table 2` solve this Diophantine equation for all non-prime-power $Q \le 200$ ($Q \notin \{94, 166\}$) and all $Q \le 600$ with prime factors in $\{2, 3, 5, 7, 11\}$, finding only non-square solutions at $Q \in \{15, 21, 46\}$. This excludes every composite $q \in \{6, 10, 12, 14, 15, 18, 20, 21, 22, 24\}$, leaving $q = 26$ ($Q = 676$) as the smallest undecided composite dimension.
  - *Classical Lloyd-dependent exclusions (Bennett 2026, `arXiv:2607.27555v1`; Zabokritskiy 2026, `arXiv:2608.01134v3`):* Rule out classical perfect $2$-codes for all $Q$ with largest prime factor $\le 13$, but rely on classical Lloyd's theorem, whose quantum counterpart has not yet been proved for non-prime-power $q$.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`3.1787 s` runtime) plus `--check-json` parameter triple checker.
- `verification_output.txt`: Verbatim output of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -W error -B verify.py
```

Check a putative parameter triple `{"n": ..., "q": ..., "K": ...}`:
```bash
python3 -W error -B verify.py --check-json candidate.json
```
