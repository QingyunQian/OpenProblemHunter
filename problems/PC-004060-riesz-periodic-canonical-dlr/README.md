# PC-4060 · Canonical DLR equations for periodic Riesz limits throughout the long-range regime

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For the positive nonzero-mode Riesz periodization, stationary subsequential limits exist and every such limit along the indicated boxes satisfies canonical DLR. The argument includes 3D Coulomb and the sub-Coulomb regime. A finite vector of Gibbs integration-by-parts identities bounds low-frequency force moments. The divergent polynomial part is kept on the left in a random matrix close to the identity. The remaining compensated stress is small by dyadic symmetrization.

Fixed-count conditional densities only. No formula for the conditional distribution of the count, no assertion about hard-wall limits, uniqueness or a sharp spherical cutoff. This is an analytic proof proposal for expert review. The key uniform estimates are in Sections 2–4.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The standard-library replay compares finite Fourier and direct force identities with energy derivatives and checks the polynomial split and exponent inequalities. The limiting estimates are analytic. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-4060](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4060)
- [Lewin, Coulomb and Riesz gases](https://arxiv.org/abs/2202.09240)
- [Leblé, planar plasma DLR](https://arxiv.org/abs/2410.04958)
- [Pei, one-dimensional periodic limits](https://arxiv.org/abs/2609.28503)
- [Thoma, non-rigid Coulomb limits and the distinction between conditioning conventions](https://arxiv.org/abs/2303.11486)
- [Rigidity via optimal transport in dimension one](https://arxiv.org/abs/2510.17257)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
