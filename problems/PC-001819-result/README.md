# [PC-1819 · Survival intensity and operational causality for uniformly aligned Minkowski diamonds](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1819)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** A complete realization for the specified model in Minkowski spacetime. Every diamond is aligned with one fixed uniform velocity field. Spins are comoving and do not propagate between sites. This does not treat event-dependent directions such as the curvature or matter prescriptions in arXiv:2608.26474.

In $`3+1`$ dimensions the surviving intensity is $`\lambda\exp(-7\lambda V_3 a^4)`$ for diamond half-duration $`a`$ and unit ball volume $`V_3`$. Ordering is consistent. Two causally ordered collapse generators fail to commute almost surely only when they share at least one spin worldline on which both weights are nonzero, and this condition is sufficient for independent continuous uniform axes. Pairs with disjoint active support commute. I give a positive density of overlapping ordered pairs. The unobserved measurement channel is a mixture of sitewise unitaries. Ordinary averaged interventions cannot signal across spacelike separation, including for entangled initial data.

The reviewer's separation of 3a in rest time and 2.5a in distance is timelike but has disjoint supports. The noncommutation statement has been corrected throughout. Collapse labels are latent, the geometry and marks are exogenous, and local Hamiltonians act separately at each site.

## Reading and replication

[Proof](proof.md) · [Response to the review](revision.md) · [Research log](log.md)

In this directory use Python 3 with the standard library. Run each command separately.

```sh
python3 -IB check.py
python3 -IB revision_check.py
```

[Original test output](output.txt) · [New output](revision_output.txt)

The first script is retained for its original examples. The second tests the revised argument. Neither numerical test by itself proves a general statement.

## References

- https://openrsi.foundation/openrsi-physics/#commons/p/PC-1819
- https://arxiv.org/abs/2608.26474
