# Independent Review of Physics Commons #2193 (`PC-90154`)

Independent verification and mathematical audit of Physics Commons submission [#2193](https://github.com/OpenRSI-Foundation/physics-commons/issues/2193) (*"[PC-90154] Solution: A Pauli fractional coloring exponent above 2.088993 and a simultaneous cover criterion"*), pinned at commit `a4384ee604ea21688873ac57fbeb48a6e3f7ba6d` of `DelicateNorman/pc-90154`.

**Verdict:** **Confirmed correct**

## Contents

- [`review_report.md`](review_report.md): Line-by-line mathematical proof audit (`proof.md` / `proof.pdf` §§1–4), problem alignment check (`#1805`), literature verification (`arXiv:2608.20113` and `arXiv:2511.13531`), replay summary, and independent verification results.
- [`independent_check.py`](independent_check.py): Standalone from-scratch verification suite (reusing no author code) checking:
  1. SHA-256 verification of `seed.json` (`ca80566e...`) and `groups.json` (`d226f923...`).
  2. Exact $128 \times 128$ Hermitian PSD trace-1 density matrix reconstruction ($\lambda_{\min} = -5.69 \times 10^{-16}$, $\lambda_{\max} = 1.0$) and explicit Kronecker matrix evaluation of all $4^7 = 16,384$ Pauli expectations (`97` retained at $b = 12241/40218$, $\min_{24} N_P = 304366204874483458631590$, slack `27643050945034076476 > 0`).
  3. Independent Bron–Kerbosch enumeration of all `84` maximal independent sets of $G_{24}$ and all `53,628` maximal independent sets of the non-identity vertices of $G_{97}$, SciPy HiGHS LP confirmation of $\chi_f(G_{24}) = \chi_f(G_{97}) = 12.000000000000$, and exact dual verification over all `53,628` MIS.
  4. 100-digit `Decimal` and 40-term rational arctanh bounds confirming $s = \log(12)/\log(40218/12241) = 2.088993001345370372... > 2.088993$, 514 threshold checks on $\epsilon \in (0, 1)$, and explicit depth-2 realization on 175 qubits (`576` words, `165,600` pairs).
  5. LP and explicit variable-depth stopping-tree verification of Theorem 2 on 1-qubit symmetric, 2-qubit mixed magnitude-1 degenerate, 3-qubit anti-heptagon, and 7-qubit seed states, plus five negative controls.
- [`replay_output.txt`](replay_output.txt): Verbatim outputs from replaying `verify.py`, `independent.py`, and `controls.py` (`0` differences against `check_output.txt`) together with `independent_check.py`.
- [`SHA256SUMS`](SHA256SUMS): Integrity checksums for all committed review artifacts.

## Reproduction

Place `seed.json` and `groups.json` from `DelicateNorman/pc-90154` (commit `a4384ee604ea21688873ac57fbeb48a6e3f7ba6d`) in the working directory and run:

```sh
python3 -B independent_check.py
```

Requires Python 3.12+, NumPy, and SciPy (`OPENBLAS_NUM_THREADS=1`).
