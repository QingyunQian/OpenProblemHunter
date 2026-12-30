# PC-10726 · Exceptional transvections from marked SYM vertices

**Partial result.** The marked products give the split exceptional Lie brackets. KLT reproduces the known single-soft zero and antisymmetric double-soft identity. The finite nonlinear action uses the standard supergravity coset construction as additional input. Deriving the scalar representative from the two Yang–Mills factors and simultaneous limits of three or more scalars remain open here.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010726/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

An operation on the two branches of the three-point SYM amplitudes determines the 70 noncompact maps on the electric and magnetic vector slots. Their bracket and real form give the split exceptional algebra. Assuming the standard scalar coset, exponential factorization gives the nonlinear shifts and compact compensator. A separate computation of KLT soft residues recovers the bracket on every hard state.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Bern et al.](https://arxiv.org/abs/1909.01358) and [the off-shell supersymmetry program](https://arxiv.org/abs/2501.02058) motivate the single-copy question.
* [Feng and He](https://arxiv.org/abs/1007.0055) supply the tree super-KLT framework. [Kallosh and Soroush](https://arxiv.org/abs/0802.4106) give the known nonlinear supergravity action of the group.
* [Arkani-Hamed, Cachazo and Kaplan](https://arxiv.org/abs/0808.1446) give the established scalar soft identities. Here the marked SYM vertices generate both blocks and their matrix bracket agrees with the independent soft residue.

Text and data CC BY 4.0. Code Apache-2.0.
