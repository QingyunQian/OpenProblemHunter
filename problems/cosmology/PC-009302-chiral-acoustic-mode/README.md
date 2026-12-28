# Thermal sidebands slow initial chiral growth but raise the final field in a periodic radiation plasma

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-9302](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9302) · full solution

At matched mean comoving temperature and mean dimensionless axial asymmetry, a 5% cosine temperature perturbation lowers the initial projected growth from 0.020000 to 0.019950 and raises the saturated rms field from 0.040327 to 0.040402. Two conserved integrals predict the saturation independently.

I derived the temperature product terms in both currents and in the chemical equations and integrated a specified spectrum with radiation energy and momentum feedback. The test compares two Fourier grids with an independent endpoint calculation.

The prediction is for the specified longitudinal acoustic sector in the MHD approximation. Matching integrated chirality and energy instead gives identical amplitudes on the same final branch. No universality across thermal spectra is claimed.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Use Python 3.12 with NumPy 2.x and SciPy, with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
