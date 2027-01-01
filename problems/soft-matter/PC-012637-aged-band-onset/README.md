# PC-12637 · Matched creep and rate startup with a continuously weakening aged network

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Preparation-dependent ductile and brittle yielding under constant shear stress](https://openrsi.foundation/openrsi-physics/commons/p/PC-012637/)

**Full solution**

For a viscoelastic material with resting contact recovery, continuous onset of contact loss and a common viscous resistance, aging switches both protocols. A relative change of five parts in ten million in the softening slope is enough to localize the main creep rise after prolonged deceleration. The rate rises from 10% to 90% of its final value in under 2% of the primary delay. The remaining 98% of the gap arrests in both old tests. The young sample stays homogeneous.

This is a constitutive existence example. The rate jump is a rapid continuous rise quantified by its 10–90% duration. The weak perturbation fixes a location and a candidate width, and the competition between regions determines whether the rest arrests. No universal switch, microscopic width selection or experimental calibration is claimed.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](coupled.py).

## Sources

- [Moorcroft and Fielding, PRL 110, 086001 (2013), Fig. 2 and step-stress discussion](https://arxiv.org/pdf/1201.6259)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-012637/)

- [Creep and preparation motivation](https://arxiv.org/abs/2312.14278)
- [Different preparation protocol for comparison](https://arxiv.org/abs/2501.17952)
