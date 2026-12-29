# PC-10728 · A source-compatible double copy of flat-space chiral correlators

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010728/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

In self-dual Yang–Mills three polarized gauge-invariant local composites admit an off-shell correlator map to light-cone self-dual gravity. The rule pairs source slots as well as bulk vertices. The gravitational fields, metric, curvature component and multiplier are explicit. Equality holds for connected regulated Wick expansions in the stated representation.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Bern et al.](https://arxiv.org/abs/1909.01358) pose the correlator question. [Multi-insertion form factors](https://arxiv.org/abs/2606.12929) retain on-shell states.
* [Chalmers and Siegel](https://arxiv.org/abs/hep-th/9606061) give the chiral action. [Monteiro and O’Connell](https://arxiv.org/abs/1105.2565) give the self-dual kinematic algebra. [Monteiro, Stark-Muchão and Wikeley](https://arxiv.org/abs/2211.12407) discuss quantum aspects.
* [Self-dual AdS correlators](https://arxiv.org/abs/2610.32957) concern a different background and observables. Here the insertions are local gauge singlets in flat space.

Text and data CC BY 4.0. Code Apache-2.0.
