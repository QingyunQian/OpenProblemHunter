# PC-12666 · A spin bound from meridional packing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012666/) · **Full solution**

With a mean-convex boundary, $|J|\le 21\pi M\mathcal L$ where $2\pi M$ is the largest orbit length and $\mathcal L$ is the finite packing length of the meridional cross-section defined in §1. All inputs to the size are lengths of orbits and meridional paths. A variant includes the ordinary perimeter. Neither statement requires an estimate of the packing by the bare perimeter. The size is a fixed multiple of the radius on a round flat ball.

The proof uses the quotient metric weighted by orbit length, positive curvature, the integrated Fiala inequality and a disjoint-ball cover. See [Dain](https://arxiv.org/abs/1305.6645), [Reiris](https://arxiv.org/abs/1406.6938) and [Khuri and Xie](https://arxiv.org/abs/1610.04892) for context.

Run `python3 verify.py` for exact checks in the flat half-disk and of the constants. The proof of the universal estimate is analytic.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
