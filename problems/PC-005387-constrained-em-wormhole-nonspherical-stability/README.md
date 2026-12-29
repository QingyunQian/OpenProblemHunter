# PC-5387 · A static antisymmetric negative direction on equal-temperature RN gluings

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5387) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11178#issuecomment-8160780669) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-005387-constrained-em-wormhole-nonspherical-stability)

**Partial result.** For identical exteriors with positive f outside the throat and r₀^(n−1) > |Q|, a scalar harmonic of degree at least two gives a strictly negative static quadratic coefficient on the specified linearized constraint space.

The result is restricted to the two-boundary static scalar sector, with the area and magnetic flux held fixed. Vector junction positivity, nonzero frequencies, dipoles and a full mode count remain open.

## Revision

Removed the vector boundary positivity and time-dependent claims, and separated a static variational direction from any full spectral result.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B static.py
```

[Output](verification_output.txt). Checks the curvature linearization and action coefficient identity for n=2 through 8, and flat radial integrals as limiting algebraic tests.

## Sources

- G. Di Ubaldo, L. V. Iliesiu, and D. Maskalaniec, An Argument for the Weak Gravity Conjecture from Constrained Wormholes (2026): https://arxiv.org/abs/2611.33415
- J. Cotler and K. Jensen, Wormholes and black hole microstates in AdS/CFT (2021): https://arxiv.org/abs/2104.00601
- H. Kodama and A. Ishibashi, Master equations for perturbations of generalized static black holes with charge in higher dimensions (2003): https://arxiv.org/abs/hep-th/0308128
