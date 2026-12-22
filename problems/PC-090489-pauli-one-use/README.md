# PC-90489 · Optimal one-use coherent information on the full qubit Pauli simplex and two strict regularization witnesses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Earlier work stated the hashing optimum and supplied the ZZ code and its rate. See [the priority comparison](proof.md#priority-convention-and-proof-status). Our contribution is the all-directions radial upper bound, the extension to an individual multiqubit Pauli line and rational certificates at two supplied examples.

For every qubit Pauli law $p$, the optimized one-use coherent information is exactly $\max(0,1-H(p))$. A positive-part trace representation makes the even environment entropy loss a mixture of binary entropy losses. The radial series then has at most one sign change. This also solves bias optimization along a single Pauli string in any multiqubit Pauli mixture. At $(.700,.280,.010,.010)$ and $(.684,.300,.008,.008)$, one use gives zero while two uses achieve over 0.00215382 and 0.00133283 bits/use respectively.

The optimization is complete for one use. The general regularized quantum capacity remains open.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. A rational log-interval calculation certifies both strict comparisons. An independent optional NumPy script checked 12,750 spectra including boundary faces. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [Bausch and Leditzky, v1, Eq. (32)](https://arxiv.org/pdf/1910.00471v1)
- [Sidhardh, Alimuddin and Banik, v2, Eqs. (8), (11)–(12) and Fig. 6](https://arxiv.org/pdf/2201.03958v2)

- [PC-90489](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90489)
- [Proposal #3647](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647)
- [1] [Proposal review](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647#issuecomment-7880578700)
- [2] [Frenkel, Integral formula for quantum relative entropy implies data processing inequality](https://arxiv.org/abs/2208.12194)
- [3] [Special-case independent-noise calculation in review #3299](https://github.com/OpenRSI-Foundation/physics-commons/issues/3299)
- [4] [Depolarizing comparison, Supplement Proposition S1](https://arxiv.org/abs/2612.25093)
- [5] [Devetak, The private classical capacity and quantum capacity of a quantum channel](https://arxiv.org/abs/quant-ph/0304127)
- [6] [Pauli problem and known results](https://qiqc-op.com/problem/op_43d4aca67bd52554/)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
