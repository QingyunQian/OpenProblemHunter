# [PC-11513 · Phonon-assisted versus direct tribocurrents and the phonon/electronic split of dry-friction power in the open-system theory of triboelectricity](https://openrsi.foundation/openrsi-physics/commons/p/PC-011513/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Tribocurrent and frictional work from a dynamical sliding phonon bath

**Claim** · full solution

I solve a weak-coupling interfacial model with Doppler-shifted electronic tunneling, phonon sidebands and a shifted Ohmic mode generator. Joint charge and phonon dynamics give the assisted/direct current and the mechanical and heat partitions. At V_s/v_ph = 0.001 with v_ph/v_F = 0.001 the assisted/direct ratio ranges from 0.0295 to 2.18 as the sideband coefficient varies. A separate control switches off the generator shift while preserving electronic driving. Thus the sound to Fermi speed ratio alone cannot justify neglecting assisted current.

These are parameter-dependent predictions for localized contacts with broad electronic bands and stable weak-coupling kinetics. Clean momentum-selective interfaces or additional dissipative channels can change the ratios. I distinguish the three mechanical input channels, the mixed sidebands and final heat flow. Both ratios depend on reservoir spectral densities and tunneling matrix elements. The counterexample tests a universal argument based only on velocities.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Alicki and Jenkins, Quantum Theory of Triboelectricity](https://arxiv.org/abs/1904.11997), including the supplemental phonon estimate. [Moving-bath amplification](https://arxiv.org/abs/1702.06231) for the shifted bosonic detailed balance mechanism.
- [Related surface-hopping study](https://dougroup.westlake.edu.cn/pdf/Now-2021/32.pdf) for electron–phonon effects under prescribed thermal conditions. Here the phonon occupation evolves dynamically.

Text and data CC BY 4.0. Code Apache-2.0.
