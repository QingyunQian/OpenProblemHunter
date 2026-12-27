# PC-13466 · A logarithmic derivative bound for homoclinic continuation under dissipation alone

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013466/) · **full solution**

Yes. I prove that absence of homoclinic tangencies on an open parameter set forces weak stability under the sole inequality |det DF| < 1. The proof controls the logarithmic derivative of the intrinsic unstable coordinate of intersections with a bounded stable region. It applies to holomorphic families of fixed dynamical degree, including across exceptional parameters in the normal-form reduction.

The main new estimate is (1). A stopped harmonic calculation on the unbranched incidence curve forces growth if the derivative is too large. A finite-order bound and disjoint visit sets on a fixed annulus contradict that growth. The proof avoids the small-order assumption on the strong stable manifold of a semi-parabolic point. The audit checks the direction of the Bedford–Smillie implication and the role of each stopping threshold.

[Proof](proof.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Dujardin and Lyubich, Stability and bifurcations for dissipative polynomial automorphisms of C²](https://arxiv.org/abs/1305.2898), Proposition 1.1, Proposition 3.14, Lemma 4.1 and §§4.2, 6.
- [Bedford and Smillie, Connectivity of J](https://arxiv.org/abs/math/9612203), Theorem 7.3 and proof of Corollary 7.4 applied to the inverse.
- [Friedland and Milnor, Dynamical properties of plane polynomial automorphisms](https://deserti.perso.math.cnrs.fr/biblio/FriedlandMilnor_dynamicalpropertiesofplanepolynomialautomorphisms.pdf), fixed point counts.
- [Buzzard, Hruska and Ilyashenko, persistence of heteroclinic intersections](https://www.math.purdue.edu/~buzzard/papers/ks29sep03.pdf), related continuation problem.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
