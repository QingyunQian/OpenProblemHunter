# PC-7943 · How common vortex circulation separates longitudinal and transverse tracer kurtoses

**Partial result.** The winding reconstruction gives a positive longitudinal component for the sampled ensembles. Full density-weighted fields give negative longitudinal excess in all five ensembles. The observed plateau and second moments are not reproduced. For the paired estimate H = 0.262 the 95% bootstrap interval is [−0.016, 0.590]. In the cutoff ensemble H = 0.065 and the longitudinal excess falls from 0.47 to 0.33. These data do not establish a robust winding contrast.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007943/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A tracer pair can sample opposite sides of the same circulating flow. The transverse increments then add coherently. The longitudinal projections tend to cancel, leaving mostly the non-Gaussian one-point contribution. In a reconstruction from the phase singularities of independently evolved condensates, the mean longitudinal excess is 0.376. The transverse excess falls from 0.532 to 0.167 across the six separations. Disconnecting the endpoints reduces the short-versus-long component contrast from 0.262 to 0.037.

This is a **sufficient mechanism for the observed shapes**, with a measurable condition on the compressible contribution. The new simulations also give a counterexample to universality. Their full fields contain too much compressive motion to reproduce the positive longitudinal excess or the measured ratio of second moments. These simulations do not identify the unique cause in the experimental shots or determine the absolute magnitude.

## Reproduction

Python 3.12.3, NumPy 2.2.6 and SciPy 1.15.3 were used. Set one CPU thread. The quick check uses the supplied summary data.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
nice -n 15 python3 -B verify.py
```

To repeat from the initial conditions, work in this directory and choose a fresh output location. There are no network inputs. The commands below write under `scratch` and leave the archived summaries unchanged.

```sh
nice -n 15 python3 -B simulate.py scratch/states
nice -n 15 python3 -B extract.py scratch/states scratch/reduction
nice -n 15 python3 -B verify.py scratch/reduction
(cd scratch/states && sha256sum -c ../../field-hashes.txt)
```

- [simulate.py](simulate.py) takes an output root and, optionally, one or more names from `ramp smooth coarse fine cutoff`. By default it generates all 68 end states, in complex128, as `<root>/<case>/psiNNN.npy`. NNN is the zero-based trajectory number. Existing files are skipped. Use a fresh directory to repeat a run. The expected serial runtime is roughly 15–25 minutes on the test CPU, subject to load. The states take about 26 MiB.
- [extract.py](extract.py) takes the root containing **all** states and a reduction directory. It reads the states in order, then writes the three files below. The recorded extraction took 23 seconds.
- [verify.py](verify.py) takes an optional reduction directory, defaulting to its own directory. It recomputes the component statistics, paired bootstrap and a direct, independent evaluation of the winding model at new tracer pairs. It took about 27 seconds. The output is [check.txt](check.txt).

The reference files have the following SHA-256 digests. Floating-point libraries can cause small differences or, in a nonlinear evolution, divergence of individual trajectories. Hashes identify this run. Use paired ensembles and the printed observables for cross-platform comparisons.

| File | SHA-256 |
|---|---|
| [field-hashes.txt](field-hashes.txt) | `957e211ea8fff6ef0dd335a0eb547f3412d20748c9e7a02cb550a5ffafa3ec90` |
| [winding.csv](winding.csv) | `0d2cc82dc158e6cf11b720df2e7f0c4beb0ae122481d2fb2e26b3c77badb6132` |
| [moments.npz](moments.npz) | `14e85d06bc87b1b25caa51aa24349ff0a3d13606f6133d5e0d5737c9db982092` |

The text manifest contains one digest per complete final wavefunction. CSV rows map each case and seed to the interior phase windings. Each array `moments[case][seed]` contains the statistics of the corresponding single state. Axes are six separations, seven field choices in `extract.labels`, two projections L and T, and 15 moments E[X^i Y^j] ordered by total degree up to four, then increasing j. X and Y are the two endpoint velocities, except in the final `split` entry where they are the solenoidal and potential increments. The `perm` moments average six sign assignments per state. The archive contains the reduced statistics and winding maps. The large wavefunctions can be regenerated using the first command.

## Sources and scope

- [M. Zhao, J. Tao and I. B. Spielman, Kolmogorov scaling in turbulent 2D Bose-Einstein condensates](https://arxiv.org/pdf/2408.04715). Experimental protocol, dGPE, Table I, Figs. 3c and 4c and the open question.
- [A. S. Bradley, T. W. Neely, X. Yu and B. P. Anderson, Turbulence in Quantum Gases](https://arxiv.org/pdf/2607.22244). Background on phase winding, sound and compressible versus incompressible diagnostics.
- [H. Mouri, A. Hori and Y. Kawashima, Vortex tubes in velocity fields of laboratory isotropic turbulence](https://arxiv.org/abs/physics/0010057). Classical precedent for connecting velocity intermittency patterns to vortex profiles. The present calculation concerns two-dimensional quantized vortices and explicitly tests joint fourth cumulants in a finite tracer window.

Text and data CC BY 4.0. Code Apache-2.0.
