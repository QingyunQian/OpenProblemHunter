# PC-5693 · Paired stiffness effects on rotational and translational relaxation along a pressure-matched series

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005693/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14385#issuecomment-8232298409) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/da0930ab187310a05074d8f00b8db3acd9c36716/problems/statistical/PC-005693-molecular-glass-rt-fragility)

**Partial result.** Changing the angular spring from 0 to 300 increases rotational relaxation and the single-molecule rotation–translation correlation in all eight seed pairs at each of three temperatures near pressure 30. At T=4 the mean correlation difference is 0.02198 ± 0.00662 and a fresh doubled-equilibration control gives 0.02560 ± 0.00554 (paired t half-widths).

A finite bent-trimer stiffness comparison at matched target pressure. Changes in the selected density are included in this contrast. Fragility in the deep glass regime and a causal link between coupling and fragility remain open.

I replace the single-model isobar versus isochore contrast with 64 new trajectories. All comparisons below have a matched geometry and independent paired seeds, with an independent equilibration control.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 matched_glass.py with g++ for T=5. Set the --T argument in the script to 6.5 or 4.0 for the other primary runs. Run python3 long.py for the preparation control. Outputs are T6.5.txt, paired.txt, T4.0.txt and long.txt. Each data row lists pair, stiffness, T, molecular and atomic pressures, density, atomic and CM relaxation, two half estimates, rotation time, correlation and displacement correlation. Run python3 diagnostics.py for [checks](diagnostics.txt). Four independent single-thread processes at most.

## Sources

- https://arxiv.org/abs/2506.21290 (R. Simon, J.-L. Barrat, and L. Berthier, Molecular motion at the experimental glass transition, Phys. Rev. X 16, 011035 (2026))
- https://arxiv.org/abs/2608.20049 (K. Ramdin and E. Lerner, Effect of molecular constraints on vibrational and quasilocalized excitations in glasses, 2026)
- https://arxiv.org/abs/0809.0163 (S.-H. Chong and W. Kob, Coupling/decoupling between translational and rotational dynamics in a supercooled molecular liquid, Phys. Rev. Lett. 102, 025702 (2009))
- https://arxiv.org/abs/cond-mat/0309579 (G. Tarjus, D. Kivelson, S. Mossa, and C. Alba-Simionesco, Disentangling density and temperature effects in the viscous slowing down of glassforming liquids, J. Chem. Phys. 120, 6135 (2004))
