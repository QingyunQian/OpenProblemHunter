# PC-15659 · Cyclic quantization through several focus points and the exterior obstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015659/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

There is a uniform singular Bohr–Sommerfeld rule for the part of the joint spectrum localized at the compact multiply pinched fiber. It consists of angular tests at the pinches and one product of Fourier and regular transport factors around the cycle. The hypotheses of PC-15659 do **not** suffice for the fiber alone to determine all eigenvalues in a spectral window. A double-pinch example on the sphere gives identical complete microlocal data there and additional eigenvalues at polynomial distance from the original spectrum.

The proof states the exact additional exterior check in the absence of localization. Run `python3 -B verify.py` with SymPy and mpmath to check the transfer identities and the example.

## Sources and scope

- [Vũ Ngọc, Bohr–Sommerfeld conditions for integrable systems with critical manifolds of focus-focus type](https://arxiv.org/pdf/math/9810137), in particular Sections 5–6, the local normal form, Theorem 6.7, Proposition 6.11 and the single-pinch Theorem 6.9. We use the local results separately at each critical point.
- [Le Floch, habilitation thesis](https://irma.math.unistra.fr/~lefloch/Recherche/habilitation_final_impression.pdf), Chapter 5, lists the issue of several pinches. The transfer rule below uses the whole cyclic graph. The separate obstruction to determining the full spectrum uses a scalar pseudodifferential example on the connected sphere.

Text and data CC BY 4.0. Code Apache-2.0.
