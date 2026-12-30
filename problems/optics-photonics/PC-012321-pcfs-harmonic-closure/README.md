# PC-12321 · Two viable frequency processes and a PCFS consistency test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012321/) · [Solution](proof.md) · [Check](verify.py) · [Research record](log.md)

The two early 1 mW PCFS columns admit both a stationary single-rate Poisson redraw law and continuous OU diffusion within 3s+0.02, even integrating over finite bins. The 0.68 s column fails a necessary positive-semidefiniteness test for every increment law with common positive weights, exponential homogeneous coherence and T₂ ≤ 3.8 ns. I withdraw the exclusions inferred from that column. A matched-contrast harmonic test can discriminate the specified models with independent calibration.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy from this directory. The script checks the deposited file digests (including reconstruction of CRLF), reproduces the deterministic bounds and fits, and simulates both the frequency increments and the photon statistics. The raw input tables are in [raw](raw/). Compare [check.txt](check.txt).

## Sources and scope

[Delteil, Buil and Hermier, PCFS of a B center](https://arxiv.org/abs/2511.11428), Eqs. 6–7, Figs. 5–9 and supplement. [Source data by the same authors](https://zenodo.org/records/18771837), version 1, CC BY 4.0, files for Figs. 5a–d, 6, 9b and S4a. The included tables retain the data and headers with normalized line endings.

The microscopic mechanism remains unresolved. The early fits are explicit feasibility witnesses. The Toeplitz test vector was supplied by the reviewer. The additional calculation gives a lower bound on the required calibration allowance. The work record is partial.

Text CC BY 4.0. Code Apache-2.0. The seven data files under raw are by Delteil, Buil and Hermier, CC BY 4.0 as linked above.
