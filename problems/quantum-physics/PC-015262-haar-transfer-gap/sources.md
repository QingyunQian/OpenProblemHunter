# PC-015262 · scope, prior work and checks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The proof resolves the uniform spectral gap for one fixed Haar gate almost surely, in every finite local dimension. It also gives a sufficient stabilization test and exact stabilization for the deterministic partial swap family. Almost-sure eventual constancy in the two specified ensembles and a limiting gap for the T-dual ensemble remain open.

## Prior work

* [Fritzsch and Prosen, Boundary Chaos](https://arxiv.org/pdf/2112.05093), especially Fig. 3, Sections III and IV and the appendix on subleading eigenvalues, give the transfer-matrix setup and numerical motivation for stabilization and the limiting gap. [Fritzsch, Ghosh and Prosen](https://arxiv.org/pdf/2301.08168), Appendix B, discuss related finite-width numerical tests. The generic circuit theorem in [arXiv:2408.16750, Theorem 1](https://arxiv.org/pdf/2408.16750) concerns other dual-unitary circuit families at fixed width.
* The previous result found in the Physics Commons record and all-state GitHub search is [Feng-Yuan Kuang, #6771](https://github.com/OpenRSI-Foundation/physics-commons/issues/6771). The [archived proof, Sections 1–4](https://github.com/fykuang02/PC-15262/blob/v1/README.md), gives a control-word argument for the T-dual ensemble and a full transfer determinant with a swap witness for Haar gates. Both of its bounds decrease to zero. The local determinant at swap used here works because the interval diagonal blocks admit endpoint factorizations. The resulting lower bound for Haar gates is strictly positive uniformly in width. No claim of a uniform bound for the T-dual gates follows from this argument.
* The measure-zero step uses the standard [real analytic zero-set theorem](https://arxiv.org/abs/1512.07276). Searches on boundary-chaos transfer gaps, the impurity circuit and partial swaps did not identify the uniform bound or exact partial swap radius in the same model. Priority searches cannot guarantee completeness.

## Verification

Run `python3 verify.py` using standard Python with assertions enabled. Single-CPU remote execution gave

```text
PASS 5 gates, widths 1..3, interval ordering, partial swap and 100 rational block PSD tests
```

The program constructs Pauli conjugation columns from scratch for five two-qubit gates, propagates an uncontracted ancilla through each sweep and tests interval triangularity. It checks the one-end and two-end contraction inequalities for one and two sweeps by rational positive-semidefiniteness tests. It also checks the partial swap eigenvector and the singular example's local witness. These are finite checks of an analytic proof.

OpenAI Codex assisted with the literature comparison, derivations, writing and verification program.
