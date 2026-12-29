# PC-6910 · A square-torus identity beyond the three generators

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006910/) · **Full solution**

At $\tau=i$ the degree-two endomorphism $1+i$ gives the identity
$$
2D_i(z)+2D_i(z+(1+i)/2)-D_i((1+i)z)+D_i((-1+i)z)=0 .
$$
Its formal symbol after any basepoint subtraction has nonzero cubic differential, whereas all three requested families have zero image. A separate pointwise test also excludes nonzero multiples.

Run [verify.py](verify.py) with standard Python 3 for exact Fourier coefficient tests, direct series residuals and cubic checks.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
