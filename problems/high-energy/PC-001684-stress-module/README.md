# PC-1684 · Helical stress modes and microcanonical gain in ABJM

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001684/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The neutral stress module gives both limiting towers and the polar quadrupole of the original small-core resonator branch. In the semiclassical weak-damping regime the ratio of adjacent-band transition strengths gives the superradiant onset without an ill-defined global rotating Gibbs trace. The tensor one-point pattern and its synchronization follow explicitly.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [ABJM](https://arxiv.org/abs/0806.1218) specifies the CFT. [Dias, Santos and Way](https://arxiv.org/abs/1505.04793), [Chesler](https://arxiv.org/abs/2109.06901) and [Cardoso et al.](https://arxiv.org/abs/1312.5323) provide the gravitational target and spectral checks.
* [Kim et al.](https://arxiv.org/abs/2305.08922) already interpret finite-spin condensates, and [Folkestad](https://arxiv.org/abs/2502.01723) discusses the symmetry breaking. [Endlich and Penco](https://arxiv.org/abs/1609.06723) give a general field-theory treatment of rotational superradiance.

Text and data CC BY 4.0. Code Apache-2.0.
