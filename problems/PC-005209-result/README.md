# PC-5209 · A signed leading term for smooth potential truncation in the grazing collision operator

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Uniform control of the grazing tail in a non-cutoff Boltzmann–Grad limit](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5209)

**Partial result**. The tagged kinetic subproblem and the collision defect on a smooth nonlinear profile. This treats a cutoff of the potential itself. It does not compare the original deterministic many-particle trajectories.

For $`s>3`$ the angularly averaged operator defect is of order $`R^{-s-1}`$ with an explicit nonzero coefficient in the tagged momentum mode. Omitted large-impact collisions alone cost only $`O(R^{2-2s})`$. I also obtain a finite-time tagged estimate in a Maxwellian bath for smooth solutions.

The kinetic estimate does not supply propagation of chaos, control recollisions, or justify taking the particle limit before removing the cutoff.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

## Earlier result and increment

Egginton and Theil, [arXiv:1712.04557](https://arxiv.org/abs/1712.04557), Lemma 2.2, already control the deflection change under truncation for power decay with exponent greater than two. Their Remark 2.3 and Section 5 give the corresponding qualitative collision-operator convergence. This includes the inverse powers considered here at the scattering level. The additional conclusions here are the signed leading coefficient at order $R^{-s-1}$, its nonvanishing in the tagged momentum mode, and the smooth finite-time Maxwellian-bath estimate. The stronger particle-level limit uses separate hypotheses.
