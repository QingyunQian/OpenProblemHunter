# PC-3895 · Overlap barrier drift, a failure of the disorder inversion and a conditional coupling bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Low-temperature interface tension between overlap phases of a three-dimensional glass former](https://openrsi.foundation/openrsi-physics/commons/p/PC-003895/)

**Partial result**

None of the 27 archived window sets passes the displacement screen. At N = 343 and T = 0.06 the apparent barrier per two areas changes by 15% with the preparation protocol. I show why the former inversion forces a subcritical answer for every positive input, and derive an independent necessary condition J ≥ T_c atanh(1/6) under a specified nearest-neighbour Ising mapping.

The revised verifier evaluates the actual displacement, energy drift and paired barrier data. Reference equilibration is also unverified. The conditional coupling bound is useful only with a fixed cell scale, fixed coupling and independent field calibration.

[Revised analysis](proof.md) · [Reproduction](verify_all.py) · [Output](verification_output.txt) · [Log](log.md)

Run `python3 verify_all.py` with NumPy 2 and SciPy from this directory to reproduce the window, barrier and mapping diagnostics in [verification_output.txt](verification_output.txt). The raw tables are historical. This revision makes no claim of new equilibrium sampling.

The original trace is retained as a historical development record. The revised analysis and scope here supersede its conclusions.

## Sources

- B. Guiselin, L. Berthier, and G. Tarjus, Statistical mechanics of coupled supercooled liquids in finite dimensions, SciPost Phys. 12, 091 (2022), https://doi.org/10.21468/SciPostPhys.12.3.091 and https://arxiv.org/abs/2105.08946
- B. Guiselin, L. Berthier, and G. Tarjus, Random-field Ising model criticality in a glass-forming liquid, Phys. Rev. E 102, 042129 (2020), https://arxiv.org/abs/2004.10555
- B. Guiselin, G. Tarjus, and L. Berthier, Static self-induced heterogeneity in glass-forming liquids: Overlap as a microscope, J. Chem. Phys. 156, 194503 (2022), https://doi.org/10.1063/5.0086517 and https://arxiv.org/abs/2201.10183
- A. A. Middleton and D. S. Fisher, Three-dimensional random-field Ising magnet: interfaces, scaling, and the nature of states, Phys. Rev. B 65, 134411 (2002)
- N. G. Fytas and V. Martin-Mayor, Universality in the three-dimensional random-field Ising model, Phys. Rev. Lett. 110, 227201 (2013)
