# PC-2957 · A uniform subexponential bound for a prescribed macroscopic circuit in the planar loop O(n) model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Existence of macroscopic loops in finite planar domains for the loop O(n) model at x = 1 and 1 < n <= 2](https://openrsi.foundation/openrsi-physics/commons/p/PC-002957/)

**Partial result**

The probability of a cycle inside the domain enclosing the central ball of radius floor(r/4) is at least exp(−o(r)), uniformly over exteriors. In addition, some contained cycle encloses a ball of radius L(r) with probability tending to one uniformly, for a deterministic L(r) such that L(r)/log r tends to infinity.

The entropy cost is sublinear because all edits occur on two deterministic rings. No decay rate for spin connectivity or uniform RSW estimate at x=1 is assumed. L(r) is nonexplicit and may be sublinear.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002957/)

[PC-002957, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/147.json) · [Crawford, Glazman, Harel and Peled, Proposition 4.11](https://arxiv.org/pdf/2001.11977) · [Glazman, Harel and Zelesko, Theorem 2](https://arxiv.org/pdf/2508.20917) · [Discussion of the Gibbs kernel discontinuity, Remark 2.4](https://arxiv.org/pdf/2306.01527)

## Prior work on this problem

Crawford, Glazman, Harel and Peled prove a torus result and a recentered Gibbs limit theorem. Glazman, Harel and Zelesko prove infinite nesting for translation-invariant Gibbs measures. I use these as inputs to a finite-volume surgery with arbitrary exterior wiring, obtaining a centered annulus bound and an amplified inradius conclusion. I found no matching Physics Commons submission. [Issue #2957](https://github.com/OpenRSI-Foundation/physics-commons/issues/2957) concerns PC-8328.
