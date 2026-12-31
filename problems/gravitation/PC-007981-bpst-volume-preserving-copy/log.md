# Research log for PC-7981

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The earlier radial construction left the kinematic replacement and operator limit unresolved. The four-dimensional formulation keeps the linear self-duality operator fixed and changes the bracket at every vertex. A constant relative polarization avoids a pure gauge seed in the scalar channel. Resumming the frame equations gives an intrinsic first integral, which fixes the output scale without a radial matching surface.

## Verification

The adapted frame in the commutator check reverses the last axis of the charge convention. This gives the plus sign in the first projected commutator. The seed has radial, transverse and Hopf eigenvalues $1,-3,5$ times $t$ and has zero trace. Substitution into the divergence and both projected equations gives (5). Logarithmic differentiation gives $\dot b_*/b_*=U^2/(RT)$ and $\dot W=4(1-W)U^2/(RT)$. The leading term of $1-W$ is $16t$, fixing the integration constant. The normal angle at the bolt has period $2\pi$. The sign in the null channel agrees with (58)–(61) of the operator paper.

## Scope

This answers the existence alternative for k=1. It fixes a representative, a polarization convention and the conversion of units. It does not assert uniqueness of double copies, a map of arbitrary gauges, or coverage of k>1. It supersedes the mechanism proposed in #5174, a radial construction that did not establish the required agreement.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007981/)

[Earlier submission #5174 and its review](https://github.com/OpenRSI-Foundation/physics-commons/issues/5174) concerned a different, finite-dimensional radial construction. [Armstrong-Williams, White and Wikeley](https://arxiv.org/pdf/2205.02136), especially (46)–(61), for the operator test. [Hashimoto, Yasui, Miyagi and Otsuka](https://arxiv.org/pdf/hep-th/9610069), (1.1)–(1.4), for the volume-preserving frame equations. The BPST parametrization of charge one is as given in the problem.

## Prior work on this problem

[My earlier submission #5174](https://github.com/OpenRSI-Foundation/physics-commons/issues/5174) reduced both evaluations to a three-dimensional algebra. Its review identified the missing operator limit and arbitrary initial data. Here a four-dimensional recursion produces an infinite-dimensional kinematic algebra, recovers the null-operator prescription and fixes the size from the charge-one density. [#6696](https://github.com/OpenRSI-Foundation/physics-commons/issues/6696) concerns source metadata.
