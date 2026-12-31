# PC-4610 · Censored Eulerian passage times in two SQG ensembles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004610/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15441#issuecomment-8231945504) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/62cb9652838b7169d02ec00dfad0d889eac34440/problems/fluid-dynamics/PC-004610-sqg-eulerian-lagrangian-predictability)

**Partial result.** A fixed-denominator restricted-time statistic removes the spurious negative Eulerian increment. The long run still contains a 1.175 intrinsic-to-Eulerian ratio. The shorter run has three fully saturated intervals. There is no common inertial-range speed factor.

These are finite-horizon averages of archived realizations. Neither a Reynolds crossover nor asymptotic scaling follows.

I restore the omitted bins and withdraw the universal speed ratio, the claimed exponent agreement, monotone steepening and the crossover extrapolation.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 test.py with NumPy on the original CSVs. [Complete bin output](test.txt).

## Sources

- N. Valade, J. Bec, and S. Thalabard, Surface quasigeostrophic turbulence: The refined study of an active scalar, J. Fluid Mech. 1021, A17 (2025), https://arxiv.org/abs/2503.16294
- V. J. Valadao, F. De Lillo, S. Musacchio, and G. Boffetta, Scaling and predictability in surface quasi-geostrophic turbulence, J. Fluid Mech. 1017, A38 (2025), https://arxiv.org/abs/2504.07914
- V. J. Valadao, M. Cencini, F. De Lillo, S. Musacchio, and G. Boffetta, Growth of small localized perturbations in surface quasi-geostrophic turbulence, J. Fluid Mech. 1043, A36 (2026), https://arxiv.org/abs/2605.08244
- A. Pumir and M. Wilkinson, A model for the shapes of advected triangles, https://arxiv.org/abs/1303.0419
- L. Biferale, G. Boffetta, A. Celani, B. J. Devenish, A. Lanotte, and F. Toschi, Multi-particle dispersion in fully developed turbulence, https://arxiv.org/abs/nlin/0503070
- G. Boffetta and S. Musacchio, Chaos and predictability of homogeneous-isotropic turbulence, https://arxiv.org/abs/1707.01648
- N. Valade, S. Thalabard, and J. Bec, Anomalous dissipation and spontaneous stochasticity in deterministic surface quasi-geostrophic flow, https://arxiv.org/abs/2210.12366
