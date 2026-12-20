# PC-90487 · Exact one-use optimization and the rank-two positivity frontier for all qudit depolarizing channels

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For every $d\ge3$ and every replacement probability $p$, a normalized projector maximizes the one-use coherent information. The optimum is the finite maximum in Eq. (1) of the proof. It is positive exactly when the rank-two input gives a positive value. In particular, $0.29106723603<p_2(3)<0.29106723604$. The proof varies two input eigenvalues, derives log-convex moment coefficients, and controls the case in which the first coefficient already favors splitting.

This solves the global single-use optimization. The general regularized capacity and its actual zero boundary remain open. No earlier multi-use achievability claim is used to prove the formula.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. A rational interval script certifies the finite rank comparisons, analytic constants and qutrit root. An optional NumPy implementation independently checked 1,728 pair variations and the flat spectra. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-90487](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90487)
- [Proposal #3639](https://github.com/OpenRSI-Foundation/physics-commons/issues/3639)
- [1] [Earlier two-dimensional witness for qutrits](https://doi.org/10.5281/zenodo.23492159)
- [2] [Frenkel, integral entropy formula](https://arxiv.org/abs/2208.12194)
- [3] [Our Pauli one-use analysis, #4332](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332)
- [4] [Cerf, asymmetric cloning in any dimension](https://arxiv.org/abs/quant-ph/9805024)
- [5] [QIQCOP, higher-dimensional depolarizing channels](https://qiqc-op.com/problem/op_6690dfacb75e8dc0/)
- [6] [Related low-noise capacity result](https://arxiv.org/abs/2612.20522v2)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
