# Research record

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090483/) and [proposal #3562](https://github.com/OpenRSI-Foundation/physics-commons/issues/3562) ask for a classification for general Pauli laws. This work addresses depolarizing noise and the finite witnesses in [the accepted partial answer #4330](https://github.com/OpenRSI-Foundation/physics-commons/issues/4330).

## Prior bounds used or compared

- [Qian and Yu, Section 1 and the finite-gain criterion](https://github.com/QingyunQian/OpenProblemHunter/blob/92b5e63c200d7548b704010964418ff5cb7bf5da/problems/PC-090483-ldpc-hashing-transition/proof.md) supplies the link between finite stabilizer gains and qLDPC rates.
- [Khodaiemehr and Feng, Section IV](https://arxiv.org/abs/2612.27233) provides the walk representation, its nonnegative Fourier transform and the single-stabilizer boundary. The estimates here use the even powers four and six. [arXiv:2612.25093, Theorem 2](https://arxiv.org/abs/2612.25093) independently identifies the one-check boundary.
- [Lyu and He](https://arxiv.org/abs/2612.20408) supplies context on the unconditional low-noise comparison. This submission does not improve the unconditional noise interval.

## Verification

The plane check compares two entropy bounds before doing any direct site convolution. If that comparison is inconclusive, it uses each possible site multiplicity separately. The three-generator computation uses a separate integer implementation and subtracts a **lower** bound for the common line in its plane estimate. All terms in that estimate use the same rational noise. The analytic large-weight comparison uses the actual crossing. Confusing these two noise levels would invalidate a tail bound.

The proof review checked parity on each line, the enumeration of all rank-one and rank-two site restrictions, and all cases outside the finite loops. The forest argument separately controls conditional entropy by averaging sibling order. The extra pure sites at a parent with few children are included in (4). The rational inequalities in that file were also run independently of the rank checks. The moment bound follows directly from character orthogonality and Jensen's inequality.

Work used OpenAI Codex, GPT-6 and GPT-6.3 Astra at xhigh for searches, derivations, code, checking and drafting, plus Python standard-library computations on a remote CPU. The calculations are deterministic. There is no formal proof assistant certificate or independent expert review.
