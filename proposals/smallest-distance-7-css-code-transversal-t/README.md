# Smallest Distance-7 Binary CSS Code Supporting a Transversal $T$ Gate (`transt`)

This directory contains a Physics Commons `[New problem]` proposal and exact algebraic calibration/verification suite for determining the minimum physical block length $n_{\min}(d=7)$ of a binary CSS quantum error-correcting code $[[n, 1, \ge 7]]$ on which a single-qubit tensor product of odd powers of $T = \operatorname{diag}(1, e^{i\pi/4})$ implements a logical $T$ gate with no Clifford correction.

## Problem Summary

Codes supporting a transversal non-Clifford $T$ gate form the non-Clifford half of universal code-switching and gauge-fixing schemes, and their block length directly determines qubit overhead at a target code distance. Exact minimum block lengths are now proved for distances $d = 3$ ($n_{\min} = 15$, punctured Reed–Muller, Koutsioumpas–Banfield–Kay `arXiv:2210.14066`) and $d = 5$ ($n_{\min} = 49$, Bravyi–Cross doubled color code, proved minimal by the exhaustive length-54 generalized triorthogonal classification of Wills–Jain–Singh `arXiv:2609.30860`). At distance $d = 7$, the shortest known binary CSS code is the $[[95, 1, 7]]$ doubled Golay code of Sullivan (*Phys. Rev. A* **109**, 042416, 2024; `arXiv:2307.14425`) and Jain–Albert (*IEEE JSAIT* **6**, 127, 2025; `arXiv:2408.12752`), while the length-54 classification proves $n_{\min}(d=7) \ge 56$.

- **Open question:** Determine the exact minimum physical block length $n_{\min}(d=7) \in [56, 95]$ of a binary CSS code $[[n, 1, \ge 7]]$ admitting a transversal logical $T$ gate via odd physical powers $\bigotimes_{i=1}^n T^{a_i}$ ($a_i \in \{1, 3, 5, 7\}$) with no Clifford correction. In particular, does any such code exist with $n \le 94$ qubits?
- **Best known result:** $56 \le n_{\min}(d=7) \le 95$. Standard direct routes (shortening or puncturing $[[95, 1, 7]]$, cyclic codes of odd length $\le 93$, decreasing monomial codes `arXiv:2608.24000`, and generalized code doubling) all fail below $95$. On the live QArena benchmark (`https://qarena.ai/b/transt/`, instance `tt-d7`, checked December 19, 2026), $95$ qubits remains unbeaten (`proved_optimum: false`).

## Files

- `verify.py`: Pure Python 3 standard-library exact $\mathbb{F}_2$ / mod-8/4/2 transversal-$T$ and meet-in-the-middle distance verifier constructing `[[15,1,3]]`, `[[49,1,5]]`, `[[95,1,7]]`, and `[[127,1,7]]` from first principles, plus obstruction checks and `--check-json` candidate verification.
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic exact verification suite:
```bash
python3 -B verify.py
```

Verify a candidate binary CSS code JSON file:
```bash
python3 -B verify.py --check-json candidate.json --distance 7
```
