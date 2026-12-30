# PC-11969 · Closed spatial span of Kerr modes in a spectrum-independent exterior topology

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011969/) · **Full solution**

In a background-fixed two-ray growth topology the stipulated discrete damped Kerr family has closed algebraic span. This span misses all nonzero compact interior tests. The modes are minimal and coefficients are unique. Only finitely supported ordinary mode series converge here.

The result resolves density and uniqueness in the stated locally convex spatial space. It does not decide the question in a prescribed Hilbert norm, a time-evolution energy space, or with real local convergence alone.

I remove the mode-dependent measure and fix the data space and topology before selecting any modes. I also show that the entire closure, including limits of nets, consists exactly of finite sums. The series limitation is explicit.

[verify.py](verify.py) uses SymPy 1.14.0 to check the frequency weight and radial power and to test the growth and interpolation steps on finite examples.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.


Run python3 -B verify.py for [finite controls](check.txt). Section 3a is an analytic existence proof.


[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13474#issuecomment-8228130795) · [Previous revision](https://github.com/QingyunQian/OpenProblemHunter/tree/3236b18dd73c95a82f726fc9ea2fed51624ffff5/problems/gravitation/PC-011969-kerr-rays)
