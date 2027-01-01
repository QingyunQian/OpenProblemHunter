# PC-11855 · An active exclusion model selecting finite bubbles, a vapor region and both inverted states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Microscopic control of microphase and bubbly phase selection](https://openrsi.foundation/openrsi-physics/commons/p/PC-011855/)

**Full solution**

I give two explicit motility and tumbling laws on a ring. At the same half filling, varying one speed ratio selects a liquid with finite vacancy strings or that liquid plus one extensive void. Changing which string controls propulsion gives the two inverted states. An exact capacity formula separates the regimes, with stabilizing exchange at the selected small size and ordinary ripening in the large-size tail.

This construction answers the particle-model question in one spatial dimension. It uses sensing of contiguous runs, not a fixed finite sensing radius. It makes no claim that the phase boundary transfers to isotropic Brownian disks.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](gap_chain.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011855/)

- [Active phase separation](https://doi.org/10.1088/1361-6633/add278)
- [Zero-range condensation](https://arxiv.org/abs/cond-mat/0302079)
