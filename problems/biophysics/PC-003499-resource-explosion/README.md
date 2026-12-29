# PC-3499 · Vanishing lifetime for the additive-noise resource lattice as written

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003499/) · Full solution

For every fixed finite positive resource time, the two unprojected SDEs in PC-3499 have no stationary probability law on any finite torus. From bounded ordinary data with a positive density of initially positive resource sites, or independent nondegenerate Gaussian starts, the probability of reaching even the first fixed observation time tends to zero as area grows.

This is a failure of avalanche scaling for the equations specified in the question. Sun et al. clip BOTH fields at zero in their simulations. That extra boundary rule suppresses the instability proved here. Scaling in the clipped simulation or a reflected diffusion remains separate.

See the [derivation](proof.md), [work record](log.md) and [verification output](checks.txt). Run `python3 -IB verify.py` in this directory to repeat the checks.

- [Sun et al., equations (1)–(2) and Methods VI.A](https://arxiv.org/pdf/2409.16394) for the equations and the simulation cutoff.
- [Sipling, Zhang and Di Ventra](https://arxiv.org/abs/2604.21071) for the motivation.

Text and data CC BY 4.0. Code Apache-2.0.
