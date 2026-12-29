# PC-1582 · A complex twist near the parabolic Hénon fixed point

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001582/) · **Full solution**

For all sufficiently large $m$, the iterate $H_2^{2m}$ carries a holomorphic rotation annulus of frequency $(\sqrt5-1)/2$ at distance $O(m^{-1})$ from the origin. The proof uses a periodic strip in a smooth projective cubic, a fixed twist obtained by scaled iteration, and convergent holomorphic changes of the parametrization.

Run `python3 verify.py` with SymPy for symbolic checks of the scaled map, chart, frame and mean identity, and a finite integer-norm check. The analytic proof establishes the infinite small-divisor bound and existence without inferring them from a computation.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
