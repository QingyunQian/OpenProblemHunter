# Research log for PC-11780

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The loop-space filtration first tests a single cyclic subgroup. The mapping-cone argument detects a secondary obstruction with an invariant bilinear form. The proof treats separately the existence, additivity and nonvanishing of this invariant, and specifies when the argument yields a dense intersection in the requested topology.

## Verification

The factorization of 1−T^{sk} uses commuting factors and implies both surjectivity and injectivity for 1−T^s. Reduction modulo p then makes every nonzero Laurent polynomial invertible. Finite dimension in degree 2m−1 kills the Hurewicz image, whereas degree 2m imposes only finitely many linear conditions on the pairing. The Laurent polynomials tested by the product classes are independent even in characteristic two.

## Scope

No finite generation in the first nonzero degree or invariant or coinvariant under the whole group is assumed. The aspherical case and the unrestricted conjecture remain open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011780/)

1. [Shelukhin and Zhang, Remark on non-contractible closed geodesics and homotopy groups](https://arxiv.org/pdf/2307.13877), Proposition 13, §3, proof of Corollary 3 and Remark 7, including their use of the repeating-powers case of Ballmann–Thorbergsson–Ziller.
2. [Hatcher, Algebraic Topology](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf), Whitehead products and mapping-cone Hopf invariants. The deck-invariant coefficient construction is given here.
3. [Contreras and Mazzucchelli, Closed geodesics and the first Betti number](https://arxiv.org/abs/2407.02995), for the broader question.
