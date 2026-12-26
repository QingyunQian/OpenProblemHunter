# PC-4501 · Certified gap enhancement on the 4 by 4 torus and a dimension-uniform exclusion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4501) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

A realizable qubit gate at (e,g)=(0.66,0.55) has full-cycle nontrivial spectral radius below 1/36, whereas Haar is above (17/100)² on the 4 by 4 torus. A weighted column test with variable powers checks all 65,534 directions of the permutation basis quotient by symmetry. A separate mismatch-count argument excludes a parameter region for consecutive axis pairs in every dimension.

The signed transfer comparison uses integer arithmetic, explicit roundoff allowances and a small open neighborhood. The all-size exclusion and the positive finite example are separate results.

## Reproduction

Run `python3 -B verify.py` with a C++17 compiler supporting signed 128-bit integers. [Certificate transcript](trace/check.txt). The proof derives the rounding and overflow bounds.

Partial solution. The circuit uses the standard paired axis order. A single enhancing gate on every allowed size and a full characterization remain open.

## Sources

[Structured gate moments](https://arxiv.org/abs/2410.24127), [non-Haar circuit depth bounds](https://arxiv.org/abs/2504.07390).
