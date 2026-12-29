# PC-5958 · Amplitude-sensitive flux and rotor braking in a rotating resonator

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005958/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

In the open-loop 643 Hz transient, the effective inductive response can feed back on the gain before braking stops it. A shared nonlinear flux factor accounts for the voltage, chirp and rate within the residuals in the solution. It leaves a testable distinction between alternative microscopic explanations.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify.py` (NumPy 2.2.6, SciPy 1.15.3 tested). This integrates the fitted autonomous system, repeats the fit with constant flux linkage, removes torque as a separate control, and independently integrates a time-domain circuit with two eddy-current truncations. The option `--refit` repeats nonlinear least squares for both voltage cutoffs. The objective can have local minima and floating-point differences. Use the supplied constants for the numerical comparison.

The paired columns of [V](V.dat), [motor](motor.dat), [frequency](freq.dat) and [apparent resistance](R.dat) are seconds and volts, Hz, Hz or ohms. These are plotted vertices with sparse or simplified line segments. They are not oscilloscope samples. To reproduce them use the arXiv PDF linked below (SHA-256 `533c17dcb21db618034d1615f333b2ef54b464df011b82d4a344d8b3e038c184`) and run `python3 -B extract.py paper.pdf` with Poppler's pdftocairo in a fresh directory. [Extraction](extract.py) locates the paths by their initial coordinates on pages 5 and 14. Axis tick calibration is linear except for the log voltage. SVG formatting or coordinates may vary with Poppler version. The rounded digits preserve the extraction and do not represent instrument precision.

## Sources and scope

- [Cromb et al., Creation of a black hole bomb instability in an electromagnetic system](https://arxiv.org/pdf/2503.24034), Figs. 3, 4, 12 and 13, Table I and induction model. All experimental coordinates are read from these published graphics.
- [NIST DLMF §10.21, Eq. 10.21.15](https://dlmf.nist.gov/10.21), Bessel product used for the independent circuit solver.
- [Skarrie, Design of Powder Core Inductors](https://www2.iea.lth.se/publications/Theses/LTH-IEA-1027.pdf), Chapter 2 on amplitude permeability. This illustrates the direction of the proposed nonlinearity, without supplying parameters for the experiment.

Text and data CC BY 4.0. Code Apache-2.0.
