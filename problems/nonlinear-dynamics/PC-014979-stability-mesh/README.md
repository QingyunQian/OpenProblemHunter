# PC-14979 · A finite-sample obstruction criterion for moderate stability

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014979/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A three-control germ is moderately structurally stable precisely when the obstruction threshold defined in the proof is positive. The tests use rational polynomial perturbation series, shrinking boxes on the controls, small-image constraints at marked points, and pruning of countable trees of finite short-trajectory tests. They allow the matching center to move. They apply to all the generic configurations in the question, with the required extra accumulation-boundary marks.

This is an infinite criterion involving all resolutions and control addresses. No finite complexity bound or catalogue by bifurcation names is asserted. Run `python3 -B verify.py` to check two finite parts of the construction.

## Sources and scope

- [Ilyashenko, Kudryashov and Schurov](https://arxiv.org/pdf/1506.06797), Definitions 4–6, for the orbital and moderate setting.
- [Goncharuk, Kudryashov and Solodovnikov](https://arxiv.org/abs/1908.02693) and [Goncharuk and Kudryashov](https://arxiv.org/abs/2003.01269) discuss unstable families and numerical invariants.
- [Dorovskiy](https://arxiv.org/pdf/2605.12636), Section 2 for the large bifurcation support setting and the PC-HC results for a stable class. The tests below handle the marked continuity sets of the question without assuming a particular normal form.

Text and data CC BY 4.0. Code Apache-2.0.
