# PC-14946 · A quantitative obstruction to reconciling CaOH(d) quenching by partial-wave reweighting

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014946/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15445#issuecomment-8232308201) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/dad1afdc3c2f65875a3f9a1adfa405682d29cac5/problems/atomic-molecular/PC-014946-caoh-intermediate-field-resonances)

**Partial result.** I withdraw the earlier resonance assignments and experimental interpretation. At 100 μK, Lmax = 4 and with hyperfine coupling, all nine inequivalent incoming waves give K(35)/K(65) > 1.82 on both radial grids. The digitized calculated curve in Fig. S10(d) gives about 0.27. Even allowing arbitrary nonnegative, field-independent entrance weights, the best simultaneous multiplicative tolerance at 35, 65 and 600 V/cm on the first grid is 2.598. The full X tensor at Lmax = 2 also preserves the wrong ordering.

This is a finite-basis exclusion of summation and normalization fixes. It does not identify the residual cause of the discrepancy, reproduce the published calculated structure or establish a resonance assignment.

The review identified the wrong peak ordering and an incomplete high-field sum. This revision adds a 0–600 V/cm overlay, recomputes the sum over all incident projections, separates the individual waves, varies the radial grid and treats the transverse trap in a separate calculation without axial symmetry. The original full-solution claim is withdrawn.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify_all.py with NumPy to audit the stored rates, channel counts, and optimal reweighting obstruction. See [output](verification_output.txt) and [overlay](comparison.png). The solver files from the prior attempt are historical except where called here.

For the slower live calculations, use python3 -B driver_smoke.py to compile the four variants and run a small check, then python3 -B recalculate.py to print the tables. Use Python 3.10 or newer, NumPy, SciPy, g++ with OpenMP and a compatible LAPACK and BLAS. The runs used single-threaded BLAS. The drivers are generated in a temporary directory by variant.py from caoh_cc_solver.cpp and the short .inc files. Their hashes disregard whitespace. The first two block calculations use identical basis parameters with two radial grids. Compare the rates rather than timings. [Smoke test](smoke.txt).

For the independently digitized reference use the [v1 PDF](https://arxiv.org/pdf/2505.09592v1) as paper.pdf, run pdftocairo -svg -f 22 -l 22 paper.pdf c.svg, then python3 -B digitize.py using Pillow, NumPy and Matplotlib. This recreates overlay.csv and comparison.png. The extraction is calibrated to the embedded raster in this version and is approximate. No experimental data are digitized.

## Sources

- N. B. Vilas, P. Robichaud, C. Hallas, G. K. Li, L. Anderegg, and J. M. Doyle, Quantum-State-Controlled Collisions of Ultracold Polyatomic Molecules, arXiv:2505.09592 (2025): https://arxiv.org/abs/2505.09592
- L. D. Augustovicova and J. L. Bohn, Ultracold collisions of polyatomic molecules: CaOH, New J. Phys. 21, 103022 (2019), arXiv:1906.09643: https://arxiv.org/abs/1906.09643
- C. Hallas, N. B. Vilas, L. Anderegg, P. Robichaud, A. Winnicki, C. Zhang, L. Cheng, and J. M. Doyle, Optical Trapping of a Polyatomic Molecule in an l-Type Parity Doublet State, Phys. Rev. Lett. 130, 153202 (2023), arXiv:2208.13762: https://arxiv.org/abs/2208.13762
- L. Anderegg, N. B. Vilas, C. Hallas, P. Robichaud, A. Jadbabaie, J. M. Doyle, and N. R. Hutzler, Quantum Control of Trapped Polyatomic Molecules for eEDM Searches, Science 382, 665 (2023), arXiv:2301.08656: https://arxiv.org/abs/2301.08656
- L. Caldwell and M. R. Tarbutt, General approach to state-insensitive optical trapping of molecules, Phys. Rev. Research 2, 013251 (2020), arXiv:1910.10689: https://arxiv.org/abs/1910.10689
- J. F. E. Croft, J. L. Bohn, and G. Quemener, Unified model of ultracold molecular collisions, Phys. Rev. A 102, 033306 (2020), arXiv:2005.13148: https://arxiv.org/abs/2005.13148
- J. L. Bohn, Inelastic collisions of ultracold polar molecules, Phys. Rev. A 63, 052714 (2001), physics/0008017: https://arxiv.org/abs/physics/0008017
- A. V. Avdeenkov and J. L. Bohn, Collisional dynamics of ultracold OH molecules in an electrostatic field, Phys. Rev. A 66, 052718 (2002), physics/0203089: https://arxiv.org/abs/physics/0203089
- D. E. Manolopoulos, An improved log derivative method for inelastic scattering, J. Chem. Phys. 85, 6425 (1986): https://doi.org/10.1063/1.451472
- B. R. Johnson, The multichannel log-derivative method for scattering calculations, J. Comput. Phys. 13, 445 (1973): https://doi.org/10.1016/0021-9991(73)90049-1
- B. R. Johnson, The renormalized Numerov method applied to calculating bound states of the coupled-channel Schroedinger equation, J. Chem. Phys. 69, 4678 (1978): https://doi.org/10.1063/1.436421
- M. Li and J. A. Coxon, High-resolution analysis of the fundamental bending vibrations in the A^2Pi and X^2Sigma+ states of CaOH and CaOD: Deperturbation of Renner-Teller, spin-orbit and K-type resonance interactions, J. Chem. Phys. 102, 2663 (1995): https://doi.org/10.1063/1.468643
