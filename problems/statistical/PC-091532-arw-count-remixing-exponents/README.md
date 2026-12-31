# PC-91532 · Equality of stationary count and remixing exponents on the line

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do stationary particle fluctuations and remixing have the same exponent in one-dimensional activated random walk?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091532/)

**Full solution**

For every fixed sleep rate $\lambda>0$ the two exponents are equal. They also equal the least concentration exponent with arbitrary deterministic recentering. On each strictly larger power scale the stationary counts have uniform exponential tails and the mean conditional total variation decays at least stretched exponentially.

The proof uses finite-scale estimates of the pinned ARW-Critical manuscript cited in the proposal. The new converse removes the loss from conditioning the sampler on all left arrows. No value for the common exponent or equality with an avalanche exponent is assumed or claimed.

## Reproduction

Read [solution.md](submission/solution.md) with the pinned sources. Run `python3 verify.py` with SymPy in submission/ for auxiliary exact checks of gluing, affine signs, the harmonic weights and reversal phases. There is no fit of an exponent.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091532/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15308)

[H] [Sublinear number variance for stationary activated random walk on the line](https://github.com/nitromannitol/ARW-Critical/blob/2482319d78955db01b04b4c611f137c9c97777df/results/03-hyperuniformity-in-one-dimension/hyperuniformity.tex), §§1, 3–5. [Repository verification notes](https://github.com/nitromannitol/ARW-Critical/blob/2482319d78955db01b04b4c611f137c9c97777df/VERIFIED.md). The proof here uses the written estimates, with their roles specified, and does not claim a formal check of this argument.

[J] [Johnson, Junge and Meisel](https://arxiv.org/pdf/2609.31843), Conjecture 1.4 and §5. [C] [Hoffman, Johnson, Junge and Meisel](https://arxiv.org/pdf/2501.17938), Theorem 1.2.

[P] [PC-13976 #10454, stationary intervals and tents](https://github.com/JD-AI-Research-Labs/physics-commons-pc13976/blob/8069871edbb2d4265f517570326bee705b618186/intervals.md). [PC-91532 proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15308).
