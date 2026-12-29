# PC-12921 · Magnetic strong Scott convergence for molecules

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012921/) · **Full solution**

Every fixed positive prefactor of the scaled field cost gives the two-spin, field-free Chandrasekhar density at each strictly subcritical nucleus. Both prefactors discussed in [#13830](https://github.com/OpenRSI-Foundation/physics-commons/issues/13830) are covered. The proof uses the actual state, with no spherical symmetry requirement on the molecule or test.

Run [verify.py](verify.py) with Python 3 and NumPy. It exercises the magnetic kinetic comparison on 40 noncommuting matrix pairs, checks the exponents exactly, then tests the localized resolvent identity and both signs of the trace inequality. The infinite-dimensional argument is analytic.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
