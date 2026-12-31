# PC-1711 · Which electric field enters the loop anomaly? A fluctuation criterion for two critical Fermi surfaces

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A generalized symmetry principle for critical Fermi-surface transitions](https://openrsi.foundation/openrsi-physics/commons/p/PC-001711/)

**Full solution**

In the stable patch and dynamically decoupled chargon descriptions a symmetry-changing criterion is the presence of conserved, regular loop currents with a nonzero physical charge Schwinger term. It holds in the Fermi liquid. Gauging the anomalous harmonics removes that realization on the other side. A spectral Ward estimate forces the fluctuation logarithm in the first case and bounds the emergent flux structure factor by O(q²) in the compressible composite liquid. A passive-response inequality handles both critical points including Hall mixing.

An infrared symmetry and response result in the parton framework, conditional on the stated regular static susceptibilities, patch Ward identities, and critical two-point composition. It does not establish those fixed points from a microscopic Hamiltonian. The scaling laws themselves were known. The test concerns the physical embedding and regular currents, so it neither diagnoses spontaneous breaking of microscopic charge conservation nor infers scaling from an abstract anomaly alone.

## Reproduction

Run `python3 verify.py` in submission/. This checks the response bound for rational kernels and the split spectral estimate with exact arithmetic. The scaling proof is analytical.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001711/)

[1] [Bipartite Fluctuations of Critical Fermi Surfaces](https://arxiv.org/abs/2404.04331), [Phys. Rev. X 15, 031035](https://doi.org/10.1103/dflw-rksw). See §§III–V, especially Eqs. (35)–(38), §VI and Apps. A, C, D and G. The fluctuation laws, loop-anomaly calculation for the liquid and the parton response framework are previous work.

[2] Else, Thorngren and Senthil, [Non-Fermi liquids as ersatz Fermi liquids](https://arxiv.org/abs/2007.07896), loop-group anomaly, filling constraints and fractionalized Fermi surfaces. The physical charge embedding in an infrared symmetry is essential.

[3] Senthil, [Theory of a continuous Mott transition in two dimensions](https://doi.org/10.1103/PhysRevB.78.045109), for the spinon and chargon critical theory.
