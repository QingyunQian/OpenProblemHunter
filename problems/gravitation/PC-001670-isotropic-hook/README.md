# PC-1670 · A rank-two isotropic bar-hook for contorted two-spheres

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001670/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A surface-natural construction selects an isotropic two-plane of the kinematical twistor near the flat hook image. Hermitianizing the induced quotient pairing gives a rank-two hook with B conjugate(B) = 0, real momentum and real angular momentum with the ordinary origin shift. The admissible class includes an explicit family of contorted spheres. The construction uses the curvature integral A itself and agrees through linear order for timelike weak-field data. It does not assume or supply a universal ambient infinity twistor.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

- [Szabados, Quasi-Local Energy-Momentum and Angular Momentum in General Relativity](https://doi.org/10.12942/lrr-2009-4), especially the discussion of (7.9), poses the combined bar-hook problem and discusses the loss of simplicity under naive averaging.
- [Godazgar and Kaderli, Penrose quasi-local energy and Kerr-Schild metrics](https://arxiv.org/abs/1807.06260), §§3–4, for the two-surface equation, linear curvature charge and contraction conventions. The new choice here uses the isotropic plane of the actual surface integral and an intrinsic quotient splitting.

Text and data CC BY 4.0. Code Apache-2.0.
