# PC-14491 · A quadratic EFT law for the invariant IWW completion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014491/) · **Full solution**

The gauge-invariant IWW completion from HKR §3.3 already suffices to quadratic order in perturbations under smooth EFT scale bounds. An endpoint estimate absorbs the difference from the square-completed entropy into the positive flux up to the first omitted EFT order. A weighted version treats contact of cuts. Sections 1, 3 and 5 spell out the derivative and late-time assumptions.

Run `python3 verify.py` with the standard library. This checks representative weighted polynomial and endpoint inequalities by exact arithmetic and the choice of powers in the interpolation bound. The spacetime argument is analytic.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
