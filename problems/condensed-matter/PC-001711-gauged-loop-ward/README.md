# PC-1711 · A sufficient loop-current criterion for L log L and conditional charge-response bounds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A generalized symmetry principle for critical Fermi-surface transitions](https://openrsi.foundation/openrsi-physics/commons/p/PC-001711/)

**Partial result**

For two-dimensional charge fluctuations I prove a sufficient condition for L log L scaling using a mixed Schwinger term and regular conserved loop currents. A separate spectral Ward estimate bounds flux fluctuations in the composite liquid. Independently, Ioffe–Larkin composition with a critical charged CFT and a passive fermion kernel gives an area-law upper bound at both critical points, including Hall mixing. The spinon Mott area bound assumes a polarization representation with bounded spectral weight.

The fluctuation laws and parton framework are prior work [1]. The critical response estimates exclude the regular mixed-current criterion by contraposition. Its absence alone is insufficient to deduce an area law. The Mott polarization assumption is independent of the loop algebra. I leave the generalized-symmetry explanation and any impossibility theorem open.

## Reproduction

Run `python3 verify.py` in submission/. This checks the response bound for rational kernels and the split spectral estimate with exact arithmetic. The scaling proof is analytical.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001711/)

[1] [Bipartite Fluctuations of Critical Fermi Surfaces](https://arxiv.org/abs/2404.04331), [Phys. Rev. X 15, 031035](https://doi.org/10.1103/dflw-rksw). See §§III–V, especially Eqs. (35)–(38), §VI and Apps. A, C, D and G. The fluctuation laws, loop-anomaly calculation for the liquid and the parton response framework are previous work.

[2] Else, Thorngren and Senthil, [Non-Fermi liquids as ersatz Fermi liquids](https://arxiv.org/abs/2007.07896), loop-group anomaly, filling constraints and fractionalized Fermi surfaces. The physical charge embedding in an infrared symmetry is essential.

[3] Senthil, [Theory of a continuous Mott transition in two dimensions](https://doi.org/10.1103/PhysRevB.78.045109), for the spinon and chargon critical theory.
