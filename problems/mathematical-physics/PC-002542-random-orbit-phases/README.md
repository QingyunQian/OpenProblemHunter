# PC-2542 · Independent short-orbit phases and the mesoscopic torus field

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002542/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For standard scalar torus graph quantization with Weyl or Toeplitz bumps, the centered field converges to the CUE mesoscopic Gaussian at a fixed angle, and the conditional laws for uniform angle converge in probability at typical samples. The single-ball independence and extensive coverage exclude a fixed geometric spinless reversal. The proof also gives counterexamples for arbitrary operator-norm symbol errors and for an almost sure reading along all allowed sequences.

Run `python3 -B verify.py` with standard Python. It checks orbit counts, the variance normalization and the extra harmonic in the weaker model.

## Sources and scope

- [Moy, Section 1.6.2 and Remark 1.2](https://arxiv.org/pdf/2610.09869) motivates the torus question and specifies the typical-sample probability convention. [Issue 7614](https://github.com/OpenRSI-Foundation/physics-commons/issues/7614) prompted the correction of the original problem. We use the corrected short time and Fourier support restrictions.
- [Faure](https://arxiv.org/abs/nlin/0610004) gives the torus trace formula for fixed smooth nonlinear Anosov maps. [Combescure, Ralston and Robert](https://arxiv.org/abs/math-ph/9807005) develop coherent-state trace methods. The proof below treats the scale-dependent kicks by centering at their actual classical trajectories.
- [Baladi and Tsujii](https://arxiv.org/abs/math/0606434) provide the dynamical determinant theorem used for the weighted orbit count.

Text and data CC BY 4.0. Code Apache-2.0.
