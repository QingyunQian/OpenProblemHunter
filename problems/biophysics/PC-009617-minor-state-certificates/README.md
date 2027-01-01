# PC-9617 · Which minor states are forced by exchange averages? Sharp certificates and indistinguishable exchange paths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separating exchange-averaged NMR data into distinct protein conformations and populations](https://openrsi.foundation/openrsi-physics/commons/p/PC-009617/)

**Full solution**

Neither the number of conformers, their structures nor even the presence of a specified 5% conformer is generally determined. Opposite parity ensembles have identical complete one- and two-coordinate exchange path laws. I give necessary and sufficient conditions for exact unique decomposition and a sharp lower population certificate with joint error. A synthetic contrast resolves the absent coordinate with a certified 3.65–4.35% population in a mixed example.

A negative solution to general recovery, with conditional inversion. The setting is the specified population-average model. The stronger time-dependent counterexample specifies exactly which experiments it preserves. No claim about a particular measured protein or an unrestricted complete set of joint probes.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](populations.py).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009617/)

- [Long-range NMR and maximum occurrence](https://pmc.ncbi.nlm.nih.gov/articles/PMC4782772/), especially the sections on occurrence and errors.
- [Conformational ensembles and regional occurrence](https://pmc.ncbi.nlm.nih.gov/articles/PMC8921464/).
- [Steady-state free precession and exchange](https://arxiv.org/abs/2605.24895), an example where the dynamics supply information beyond averages.

## Prior work on this problem

Regional minimum and maximum occurrence are established NMR methods. I give a measurement-space certificate with no fixed grid, a uniqueness criterion for the whole atomic decomposition and a counterexample preserving even separate time-dependent signal laws. No previous Commons solution was found.
