# PC-7966 · A positive microscopic trace norm and a charge-driven rotation with a backward sample

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7966) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

A skew-adjoint matrix rotation preserves the full Hilbert-Schmidt amplitude norm through every contact. On an invariant two-branch sector a backward sample gives a Born martingale in the weak-contact limit. Omitting it changes reduction but preserves the norm.

Whole positive-norm construction for a specified microscopic model, with no trajectory normalization. The operator identity holds beyond the scalar sector.

A designed conjugation-invariant trace model with an isometric physical sector. The reduction example uses fresh cells, fixed branch phases and the diffusion limit. It establishes sufficiency, not generic emergence from equilibrium.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3 and NumPy.

## References

[Related PC-10940 contact model](https://github.com/OpenRSI-Foundation/physics-commons/issues/10481), [Adler](https://arxiv.org/abs/hep-th/0206120), [effective record dynamics](https://arxiv.org/abs/2610.10569). [Prior normalization proposal](https://arxiv.org/abs/2305.06706).
