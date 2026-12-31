# PC-14946 · CaOH(d) quenching at the published orbital cutoff and a three-field exclusion of entrance reweighting

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

With all incident projections and Lmax = 16, the axial calculation gives quenching rates of 78.2283, 24.1855 and 2.6984 in units of 10⁻¹¹ cm³/s at 35, 65 and 600 V/cm, respectively. The published calculated curve gives approximately 6.27, 23.20 and 0.80. Even allowing arbitrary field-independent nonnegative incident weights, the optimal simultaneous multiplicative fit at 16 still needs a factor of 2.51486.

This is a partial result. It excludes the smaller orbital cutoff and fixed entrance reweighting as sufficient explanations within this axial model. The finite comparison bounds changes through the paper's cutoff. The infinite tail is conditional, particularly at 600 V/cm. The underlying model discrepancy, the identification of temporary states and their contribution to experimental loss remain open.

This extends the [first revision](https://github.com/QingyunQian/OpenProblemHunter/tree/1d439038a26b076970b72a626bacf3f61a0fbca6/problems/atomic-molecular/PC-014946-caoh-intermediate-field-resonances) of [#15445](https://github.com/OpenRSI-Foundation/physics-commons/issues/15445). In response to the [second review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15445#issuecomment-8243707724), I recomputed all seven even orbital cutoffs from 4 to 16. Some high incident waves reverse the two-field ordering, so the previous two-field proof is replaced at high cutoffs by a three-field inequality.

[Full proof](proof.md) · [Numerical audit](convergence.txt) · [Weighting certificate](dual.txt) · [Run record](trace/revision.md) · [Log](log.md)

![All incident projections against Fig. S10(d)](cutoffs.png)

## Reproduction

Use Python 3.12 and NumPy for the saved tables. The independent angular and radial calculations also use g++ with OpenMP, LAPACK/BLAS and SciPy. The plotted data come from the three tabulated fields only. The original 0–600 V/cm overlay below remains at cutoff 4.

~~~sh
sha256sum -c SHA256SUMS
python3 -B verify_all.py
~~~

[Combined output](verification_output.txt). For live propagation use a fresh copy of this directory without a scan_runs cache. The optional argument 24 sets the number of independent CPU workers for scan.py. The three finer-grid control calculations run separately with one process per field.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B angular.py
python3 -B scan.py 24
python3 -B match.py
python3 -B convergence.py
python3 -B dual.py
python3 -B plot_cutoffs.py
~~~

The plot requires Matplotlib. Printed floating-point rates may differ in their last digits across libraries. The rational comparisons refer to the archived decimals. Check the rates before replacing the data used in the audit.

## Earlier reproduction instructions for the smaller bases

Run python3 -B verify_all.py with NumPy to audit the stored rates, channel counts, and optimal reweighting obstruction. See the first part of the [output](verification_output.txt) and [overlay](comparison.png). The solver files from the prior attempt are historical except where called here.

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
