# PC-10735 · Twistor line response for gluon trees on nonchiral waves

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010735/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The full twistor Yang–Mills action leads to an exact curvature-dependent inverse on the constrained line modes. A cubic recursion with a vertical contact term computes all trees, explicitly by quadratures for two-polarization Cartan plane waves, and specializes to the self-dual line functional.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Mason](https://arxiv.org/abs/hep-th/0507269) and [Boels, Mason and Skinner](https://arxiv.org/abs/hep-th/0604040) give the full twistor actions and spacetime reductions.
* [Adamo et al.](https://arxiv.org/abs/1810.05115) already give the plane-wave spacetime rules and four-gluon amplitude. [Adamo, Mason and Sharma](https://arxiv.org/abs/2010.14996) give the chiral target.
* [The double-copy white paper](https://arxiv.org/abs/2204.06547), [Adamo and Klisch](https://arxiv.org/abs/2406.04539) and [Adamo et al. on Schwarzschild](https://arxiv.org/abs/2607.06236) provide context for the broader problem. The construction uses the gauge alternative only.

Text and data CC BY 4.0. Code Apache-2.0.
