# PC-11969 · Spatial minimality and incompleteness on two exterior rays

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011969/) · **Full solution**

For each stipulated discrete damped family there is a fixed weighted Hilbert norm on the real exterior and two rays. The modes are minimal, their closed span misses every nonzero compact interior test, and convergent expansions are unique. An infinite family admits absolutely convergent expansions with every coefficient nonzero.

The space is selectable. The contour measure is constructed from the whole mode family and has atoms. The result does not settle a preassigned energy norm or convergence on the real exterior alone.

The reviewer correctly observed that the old topology disallows infinite series. New §3a uses countably many measures and a single Hilbert norm, retaining the obstruction to density and removing the vacuity of series uniqueness.

[verify.py](verify.py) uses SymPy 1.14.0 to check the frequency weight and radial power and to test the growth and interpolation steps on finite examples.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.


Run python3 -B verify.py for [finite controls](check.txt). Section 3a is an analytic existence proof.
