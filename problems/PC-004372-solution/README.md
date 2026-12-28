# [PC-4372 · Non-Gaussian FBI localizers for analyticity in scattering threshold regions](https://openrsi.foundation/openrsi-physics/commons/p/PC-004372/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Anisotropic localizers for one equal-mass shell path

**Partial result.** The graph inverse gives a certificate beyond a centred isotropic threshold ball. An elongated quadratic works on the entire same path. The gain comes from anisotropy, and no extra imaginary depth or new physical shell points are established.

This compares inversion certificates only. An intrinsic advantage over anisotropic Gaussians remains open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9193#issuecomment-8106675403) suggested the quadratic comparison. Local physical s + i0 analyticity is already available from [Appendix A.2](https://arxiv.org/abs/2310.12199).

**Fourier convention.** I use the all-outgoing momenta of the lecture notes with $`e^{-i\sum p_i\cdot x_i}`$. The final pair has energy $`3+i\eta`$ and $`\operatorname{Im}s=6\eta>0`$. This corrects the sign of the real energy in the earlier version. The localizer comparison and contour constants are unchanged.

The comparison is for one centered inversion in the stated Euclidean control norm. It does not claim optimality over overlapping balls or analytic continuation by other methods. The assumed odd and even thresholds, stable external mass and connected reduction are explicit.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and NumPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Source lecture notes, Sec. 3.1 and Sec. 3.2](https://arxiv.org/pdf/2502.13021), especially Eqs. (3.8)–(3.10), (3.16)–(3.24) and the question after Example 3.4.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9193#issuecomment-8106675403) · [Revised argument](proof.md)
