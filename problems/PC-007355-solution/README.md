# [PC-7355 · Parity of the directional twists in slab tilings](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7355)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An odd relative slab twist on 40 cubes and an evenness theorem for every box

**Full solution.** Part (a) is false. Two covers of a contractible 40-cube region have z-twists differing by one, verified with an explicit common exterior on a contractible projection. Part (b) is true. A signed square-operation argument proves parity invariance in boxes, and a parallel reference gives evenness on all three axes.

The counterexample uses the relative-twist convention in PC-7355. Its direct determinant calculation is separate from the all-size box proof. A layer diagram and an exact integer verifier accompany the argument.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. The exploratory matching search used NetworkX, and the final verifier needs no external package. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

- Alencar, Saldanha and Vieira, [Slab tilings, flips and the triple twist](https://arxiv.org/abs/2407.08684), Conjecture 8.1 in the arXiv version.
- Milet and Saldanha, [Domino tilings of three-dimensional regions](https://arxiv.org/abs/1410.7693), the twist and common exterior construction.
- Klivans and Saldanha, [Domino tilings and flips in dimensions 4 and higher](https://arxiv.org/abs/2007.08474), lattice signing and Lemma 3.6.

Text and data CC BY 4.0. Code Apache-2.0.
