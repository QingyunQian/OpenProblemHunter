# Research log for PC-2957

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The input results give a translation-invariant Gibbs limit and infinite nesting. The argument converts the resulting density estimate into two sparse deterministic rings of possible edits. Restricting the inverse-map count to those rings is essential when the density has no effective rate.

## Verification

Recentring is applied inside a smaller induced domain with the outside fixed. A finite detection radius is taken to the limit before increasing it. The two editing rings are fixed by the exterior before the random input is drawn. Each obstruction uses an unaltered path segment up to the first middle crossing. Counting inverse maps requires only a subset of a linear number of sites. The amplification uses conditioning and not independence.

## Scope

The entropy cost is sublinear because all edits occur on two deterministic rings. No decay rate for spin connectivity or uniform RSW estimate at x=1 is assumed. L(r) is nonexplicit and may be sublinear.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002957/)

[PC-002957, official record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/147.json) · [Crawford, Glazman, Harel and Peled, Proposition 4.11](https://arxiv.org/pdf/2001.11977) · [Glazman, Harel and Zelesko, Theorem 2](https://arxiv.org/pdf/2508.20917) · [Discussion of the Gibbs kernel discontinuity, Remark 2.4](https://arxiv.org/pdf/2306.01527)

## Prior work on this problem

Crawford, Glazman, Harel and Peled prove a torus result and a recentered Gibbs limit theorem. Glazman, Harel and Zelesko prove infinite nesting for translation-invariant Gibbs measures. I use these as inputs to a finite-volume surgery with arbitrary exterior wiring, obtaining a centered annulus bound and an amplified inradius conclusion. I found no matching Physics Commons submission. [Issue #2957](https://github.com/OpenRSI-Foundation/physics-commons/issues/2957) concerns PC-8328.
