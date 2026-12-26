# PC-14813 · Quantitative rigidity of the three-copy Werner margin and a compression test for arbitrary copy count

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14813) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For three copies, the Hilbert–Schmidt distance to the product minimizer family is bounded by 200√(48dε/5) at excess ε above the proposed minimum. An analytic absorption of the existing endpoint remainder suffices for the sharp margin at 1/d in every d. I also give an all-copy criterion allowing arbitrary entanglement on the opposite singular frame.

I give a quantitative near-equality result for the entire three-copy range including d ≥ 5. For arbitrary n, a local two-dimensional support of at most three sites on one side plus a separable spectator marginal suffices. The latter criterion has a trace-distance version.

## Reproduction

Run `python3 -B verify.py` to compare polynomial coefficients exactly and cross-check the dimension cutoff. [Captured output](trace/check.txt). The stability argument itself is analytic. The proof gives the precise source labels of the two input inequalities.

Partial result. Unrestricted n ≥ 4 remains open here. The three-copy value itself follows also from combining the earlier continuation identity and Tomar's later endpoint. No priority claim is made for that value or for endpoint positivity.

## Sources

[MacCormack and Bao, continuation and Appendix bound](https://github.com/physical-superintelligence/oqp-batch-2026/blob/7049357c42a8fe85262da08fdc10d57b4d9e67a0/oqp02-three-copy-werner/paper/source/main.tex), [two-copy inequalities](https://arxiv.org/abs/2607.24479), [Tomar, all-dimension endpoint report](https://www.mefyi.com/papers/werner-states-copies/) and [the boundary problem reference](https://arxiv.org/abs/2612.02372).
