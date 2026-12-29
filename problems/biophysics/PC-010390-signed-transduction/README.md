# PC-10390 · Signed energy and information currents with unequal motor steps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010390/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Public research record](log.md)

At the specified load my discrete kinesin transfers 407.38 kBT/s and contributes −172.05 nats/s to mutual information. A mismatched 8:3 synthase with three unequal catalytic substeps gives 931.49 kBT/s and +0.965 nats/s. Two synthases with identical speed, power and drives can have opposite information currents, so measuring the rotation rate does not fix the answer.

Steady stochastic-model predictions. The fitted or assumed kinetic rates and coupling must be distinguished from measured mean speeds. These numerical signs do not identify an individual motor from a force–velocity curve.

Run `python3 -B verify.py` with NumPy and SciPy.

## Sources

- [Leighton and Sivak, Eqs. (9), (18) and applications](https://arxiv.org/pdf/2209.12084) give subsystem bounds, drive scales, step size and cargo diffusivities.
- [Grelier et al.](https://arxiv.org/pdf/2304.06690) analyze information in an autonomous rotary model. [Prior kinesin work](https://arxiv.org/abs/2607.18905) discusses discrete two-state stepping and time-scale separation.
- [Watt et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2947889/) give the animal mitochondrial ring count. [Bovine rotation experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC6983367/) and [substep comparison](https://pmc.ncbi.nlm.nih.gov/articles/PMC7703542/) motivate the unequal substep test.

Text CC BY 4.0. Code Apache-2.0.
