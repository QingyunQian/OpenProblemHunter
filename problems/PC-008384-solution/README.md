# PC-8384 · A local unfolding from two timed returns to a persistent homoclinic contact of arbitrary order

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008384/) · **full solution**

Yes. For a persistent homoclinic contact of any finite order, variation of the log-modulus ratio produces a nonpersistent tangency for the same saddle on a different homoclinic orbit. Near regular parameters of the ratio with locally constant contact multiplicity, the new tangencies occur arbitrarily close in parameter space.

More precisely, one can select quadratically tangent orbits unfolding with nonzero speed at order n² distinct parameters on a small disk patch, using O(n) returns. The normalized counting measures of the selected parameters have an explicit positive density given in equation (1) of lattice.md.

This is a local result in the tangency convention of Section 3.1 of the cited paper. Two visits first provide a transverse excursion. Independent long passages on either side of the persistent contact give an exponential parameter dependence after rescaling. Its discriminant forces an unfolding. No global polynomial extension, dissipation or generic quadratic hypothesis is needed. The counting law concerns a separated selection of secondary parameters. To reach the quadratic scale for high-order primary contacts I normalize the two lowest strips of monomials and keep the first surviving slope terms of both returning graphs.

[Proof](proof.md) · [Quadratic unfoldings and their density](lattice.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [R. Dujardin, Degenerate homoclinic bifurcations in complex dimension 2](https://arxiv.org/abs/2306.08160), Section 1 after Corollary B.3, Sections 3.1 and 5 for conventions, context and return geometry.
- Theorem A.1 of [Dujardin's paper](https://arxiv.org/pdf/2306.08160#page=2) gives context for quadratic approximation starting from a nonpersistent tangency.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
