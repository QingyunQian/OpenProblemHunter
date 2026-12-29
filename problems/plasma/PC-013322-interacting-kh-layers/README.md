# PC-13322 · Contact between Kelvin–Helmholtz layers need not flatten magnetic strength

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013322/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A paired incompressible MHD experiment compares interacting layers with widely separated ones. At late times the field-strength range across a complete switchback is larger for interacting layers, even after subtracting the early contrast. An induction-equation criterion specifies the additional cancellation needed for near-uniform strength. The result rules out contact as a sufficient mechanism.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Ruffolo et al., shear-driven transition](https://arxiv.org/abs/2009.06537), [PSP pressure-balance domains](https://arxiv.org/abs/2110.08506) and [review, §3.4](https://link.springer.com/article/10.1007/s11214-026-01296-5) motivate the comparison. This is a separate incompressible experiment with a spacing control. The original compressible 3D calculation is not reproduced.
* In the solution directory run `python3 -B verify.py > check.txt`, then `python3 -B compare.py`. The four evolutions can take several minutes on one CPU. The [comparison script](compare.py) reads that file, checks the contrasts and produces the [secondary output](comparison.txt). Missing diagnostic samples are coded −1.

Text and data CC BY 4.0. Code Apache-2.0.
