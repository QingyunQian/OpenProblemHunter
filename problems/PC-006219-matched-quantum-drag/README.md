# PC-6219 · An infrared Drude instability and matched quantum drag in the stable order of limits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For identical local Drude half-spaces with full retardation, the infinitely extended system has an infrared obstruction to stationarity. In the symmetric frame there is an exponentially growing TM mode for every nonzero subluminal plate speed if arbitrarily long waves are allowed. Taking low speed at fixed infrared cutoff first instead gives explicit cubic coefficients with electric and magnetic losses. For the damped dipole we give intrinsic and induced coefficients with static dressing and the pairwise work balance.

The instability concerns the linear, fully retarded infinite system at imposed velocities. The stationary plate coefficient uses the opposite order of limits. No stationary drag is assigned to a growing mode.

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
