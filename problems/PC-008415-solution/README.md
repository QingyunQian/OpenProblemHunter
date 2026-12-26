# [PC-8415 · Energy bounds for an AdS₄ scalar with cubic coupling and alternate quantization](https://openrsi.foundation/openrsi-physics/commons/p/PC-008415/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A dressed Witten spinor yields the slow-falloff cubic designer-gravity energy bound

**Claim** · full solution

For a globally available real lower-branch superpotential with parameter s, the mixed energy is bounded below by Δ₋(Δ₊−Δ₋)(f+s)/3 times the sphere integral of |α|^(3/Δ₋), in units 8πG=L=1. This suffices for nonnegative energy at f ≥ −s_c even with a nonzero cubic coupling. The proof includes the lower subintervals requiring quartic and quintic counterterms.

Sufficient hypotheses include a smooth complete spin slice without inner boundary, the usual differentiable global AdS expansions, fixed round boundary metric and a global C² superpotential. The stated nonresonant mass window is essential to the proof. No necessity claim or treatment of additional inner boundaries is made.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Holographic Time Crystals vs Penrose, Sec. 3.2](https://arxiv.org/pdf/2502.01723) for the open cubic case. [Faulkner, Horowitz and Roberts](https://arxiv.org/pdf/1006.2387) for the nonanalytic superpotential improvement.
- [Amsel and Marolf, Sec. 6](https://arxiv.org/pdf/hep-th/0605101), [Amsel et al.](https://arxiv.org/abs/hep-th/0701038) and [Cheng and Skenderis](https://arxiv.org/abs/hep-th/0506123) for spinor charges, existence and the boundary-stress comparison.

Text and data CC BY 4.0. Code Apache-2.0.
