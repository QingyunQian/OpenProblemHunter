# PC-12637 · A paired aging model with a shear-rate jump at matched excess creep stress

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Preparation-dependent ductile and brittle yielding under constant shear stress](https://openrsi.foundation/openrsi-physics/commons/p/PC-012637/)

**Full solution**

In a viscoelastic model with physical waiting after rejuvenation I obtain gradual homogeneous yielding in the young sample and an abrupt localized rate-startup stress drop in the aged one. At equal excess over the actual creep thresholds the same preparations switch from smooth uniform flow to decelerating creep followed by a 41-fold mean rate jump in a 2 percent layer. The jump contrast and delay can both grow without bound.

This answers the model option. The layer is selected by a small imperfection in exhaustion strain. The model predicts neither the spontaneous band width nor the behavior of a particular laboratory paste. The band under stress control eventually spreads.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](paired.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-012637/)

- [Creep and preparation motivation](https://arxiv.org/abs/2312.14278)
- [Different preparation protocol for comparison](https://arxiv.org/abs/2501.17952)
