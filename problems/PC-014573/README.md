# PC-14573 · A macroscopic deficit below Laughlin angular momentum costs extensive contact energy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14573) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For arbitrary bosonic LLL states including mixtures, E=o(N) implies liminf L/N² ≥ 1. Both sector minima and the convexified yrast curve have order N throughout compact subintervals of 0 < L/N² < 1. Conversely at L/N² tending to 1 their specific energy vanishes.

I establish matching orders for every fixed filling above one half and locate the onset of vanishing specific energy. The proof uses interior disk restrictions, an exponential orbital weight, uniform control of discarded particle counts and a finite-block contact estimate. It requires no thermodynamic gap assumption.

## Reproduction

Run `python3 -B verify.py` for exact finite checks of the exponent inequalities and the annulus angular momentum identity. See [the output](trace/check.txt). Section 2 of the proof distinguishes the physical particle count second moment from the square of its compression.

Partial solution of the macro-challenge. The result concerns order and the zero-specific-energy threshold. It leaves the exact leading coefficient, all cusp selections and topological order open. Contact normalization is given in the proof.

## Sources

[Rotating Bose gases](https://arxiv.org/abs/2209.14215), [Fetter review](https://arxiv.org/abs/0810.4398), [incompressibility in the Laughlin phase](https://arxiv.org/abs/1402.5799) and [rigidity of the Laughlin liquid](https://arxiv.org/abs/1609.03818).
