# PC-14250 · Bow and twist admit arbitrarily long line-tied force-free layers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014250/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

An analytic family has a finite shear-reversal thickness, a fixed transverse sheet length, prescribed guide and reversing fields, and arbitrarily large plate separation. Its in-surface curvature comes from twist. Merely adding a normal curvature force to the planar estimate cannot supply it. The construction tests the three fixed quantities in the question and leaves stability and a prescribed full footpoint mapping separate.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Klimchuk et al., planar estimate and the final bowing question](https://arxiv.org/pdf/2307.13825), [background on helical MHD flux reduction](https://arxiv.org/abs/physics/9907004).

Text and data CC BY 4.0. Code Apache-2.0.
