# PC-6219 · Long-wave Drude instability and conditional drag coefficients in matched conventions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

At imposed speeds the infinite retarded local Drude model admits a growing TM mode at arbitrarily small nonzero speed. We derive the parallel branch scaling. For a stationary regulated calculation we extract the cubic coefficient on a fixed wave-number annulus before removing cutoffs. A normalization audit identifies a factor four in the TE channel and splits the dilute dipole ratio $30/7$ into a noise factor $2$ and a spatial integral ratio $15/7$. A Cartesian derivative calculation checks the latter independently. We also compare intrinsic and induced dipole loss with the equilibrium-noise prescription.

The plate coefficient is conditional. We assume a stationary retarded solution for the retained modes at each sufficiently small speed, with a well-defined Drude field and current sector. We have not established stability for every retained wave vector. The infrared instability result does not use this assumption.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Angle and radial checks, the multiple-scattering sum and three small-speed Drude dispersion tests passed. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-6219](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6219)
- [The Reality of Casimir Friction](https://arxiv.org/abs/1508.00626)
- [Plate kinematics and polarizations, Eq. 22](https://juser.fz-juelich.de/record/2765/files/PhysRevB.78.155437.pdf)
- [Failure of local thermal equilibrium](https://arxiv.org/abs/1604.06405)
- [Quantum Rolling Friction, Eqs. 5–6](https://arxiv.org/abs/1809.05915)
- [Microscopic Quantum Friction](https://arxiv.org/abs/2601.13265)
- [Steady-state spectrum tensor](https://doi.org/10.1088/1742-5468/ae69ba)
- [Stable-to-unstable transition in quantum friction](https://arxiv.org/abs/2402.09074)

Original text and data under CC BY 4.0. Original code under Apache-2.0.

## Additional checks after submission

The [infrared scaling supplement](infrared-scaling.md) derives the low-speed edge of the unstable parallel TM branch and its peak growth. It includes a [field transfer calculation](skin.py) and [twelve test cases](skin-output.txt). The [redacted research records](trace/research-commands.jsonl) and [archive guide](../../evidence/2026-12-20-cross-field/README.md) give additional context on the work leading to the original submission.

[Matched coefficients](matching.md) · [Exact checks](coefficients.py) · [Output](coefficients.txt). Run python3 -B coefficients.py with SymPy 1.14.0.

- [Høye and Brevik, Eqs. 64–66](https://arxiv.org/pdf/1403.6635)
- [Volokitin and Persson, Eqs. 22–23](https://arxiv.org/pdf/0807.1004)
- [Dedkov, Eqs. 15–20](https://www.mdpi.com/2624-8174/6/1/2)
- [Dipole comparison, version 2](https://arxiv.org/pdf/2501.17793v2)
- [Dilute comparison, version 1](https://arxiv.org/pdf/2601.13265v1)
