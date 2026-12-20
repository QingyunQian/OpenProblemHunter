# PC-90483 · A uniform qLDPC rate penalty through the Lyu–He endpoint and a single depolarizing transition

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

At total depolarizing error $0<p\le p_\star\simeq0.14639457$, including the endpoint of Lyu and He, every fixed $(w,v)$ imposes a strictly positive rate loss below hashing. The proof packs disjoint generators and extracts a linear Rényi–Shannon gap inside the error cosets. A one-generator affinity test plus fixed-block concatenation strictly exceeds hashing for $p_b<p<p_h$ with $p_b\simeq0.18384$ and $p_h$ the first hashing zero. In fact there is just one transition: below the infimum of finite stabilizer gain, attainment is impossible, and above it strict excess is possible. We also give full-support independent-noise exclusions.

The critical location within the two bounds and equality there in general remain open. No efficient decoder or practical check-size bound is claimed.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. An overlapping-check example audits the conditional entropy chain. Exact rational arithmetic checks a strict positive-gain certificate at total error 0.185. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-90483](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90483)
- [Proposal #3562](https://github.com/OpenRSI-Foundation/physics-commons/issues/3562)
- [1] The proposal above and [QIQCOP, Quantum LDPC codes at the Pauli hashing bound](https://qiqc-op.com/problem/op_4830398d0c2feb5f/)
- [2] [Lyu and He, The Capacity of CSS and Stabilizer Codes over Pauli Channels](https://arxiv.org/pdf/2612.20408), in particular (14), (19), Theorems V.1 and VI.1
- [3] [On the Low-Noise Quantum Capacity of the Depolarizing Channel](https://arxiv.org/abs/2612.27233), single-direction threshold and stabilizer analysis
- [4] [Stabilizer-Code Channel Transforms Beyond Repetition Codes for Improved Hashing Bounds](https://arxiv.org/abs/2601.15505)
- [5] [Leverrier and Zémor, Quantum Tanner codes](https://arxiv.org/abs/2202.13641)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
