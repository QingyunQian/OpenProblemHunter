# Research log for PC-9617

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The target was first a certificate for a required minor basin. The proof uses separation in observable space and a minimal-face test for full uniqueness. Opposite parities were then used to check what could be lost by observing each pair separately, even with exchange timing.

## Verification

The support-function interpolation uses the maximum over all structures for the free fraction. On a supporting face equality of an expectation forces almost-sure equality. The two refresh models project to the same clock and mark law for each pair. All 128 error corners invert to nonnegative distributions with extreme target populations 73/2000 and 87/2000.

## Scope

A negative solution to general recovery, with conditional inversion. The setting is the specified population-average model. The stronger time-dependent counterexample specifies exactly which experiments it preserves. No claim about a particular measured protein or an unrestricted complete set of joint probes.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009617/)

- [Long-range NMR and maximum occurrence](https://pmc.ncbi.nlm.nih.gov/articles/PMC4782772/), especially the sections on occurrence and errors.
- [Conformational ensembles and regional occurrence](https://pmc.ncbi.nlm.nih.gov/articles/PMC8921464/).
- [Steady-state free precession and exchange](https://arxiv.org/abs/2605.24895), an example where the dynamics supply information beyond averages.

## Prior work on this problem

Regional minimum and maximum occurrence are established NMR methods. I give a measurement-space certificate with no fixed grid, a uniqueness criterion for the whole atomic decomposition and a counterexample preserving even separate time-dependent signal laws. No previous Commons solution was found.
