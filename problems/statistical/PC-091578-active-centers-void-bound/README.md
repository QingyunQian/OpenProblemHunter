# PC-91578 · Retaining active-center restrictions lowers the high-dimensional void threshold bound to 4.445d

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the critical void density of the Poisson Lorentz gas divided by dimension converge?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091578/)

**Partial result**

For all sufficiently large $d$, $\Phi_p(d)\le4.445d$. At that density the probability of a vacant connection from zero to distance $sr_d/\sqrt d$ is at most $\exp(-cds)$ for all sufficiently large $s,d$ and an absolute $c>0$.

This improves the upper coefficient 4.475 of Cao, #16025. The proof keeps the active-center restrictions in the nearest-point integral and tightens the projection cutoff for paired leaves. It does not establish convergence. The old numerical lemmas come from Cao's computer-assisted proof.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091578/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15747)

[Proposal #15747](https://github.com/OpenRSI-Foundation/physics-commons/issues/15747), [Charbonneau and Michelen](https://arxiv.org/abs/2611.07196), Remark 2 and Appendix A.1, and [Cao, #16025](https://github.com/OpenRSI-Foundation/physics-commons/issues/16025), [fixed manuscript](https://github.com/gitchw/physics-commons-contributions/blob/81a06fc17bea9f214700e82649214a064137c42c/pc91578/proof.md), especially the tree, nearest-point area formula and insertion estimate in §§1–3. The new rate replaces the near-cap coefficient C by C−0.79 with an explicit allowance for small active sets.

## Prior work on this problem

[Cao #16025](https://github.com/OpenRSI-Foundation/physics-commons/issues/16025) gives 4.475 and supplies the tree construction and published rational bounds. The active-center and projected-radius restrictions lower that upper bound to 4.445.
