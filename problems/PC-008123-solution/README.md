# [PC-8123 · Invariant area of triangular trajectories on a nice wire](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8123)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A smooth nice wire in dimension 14 with an open set of three-periodic chords

**Full solution.** The zero-area statement is false in arbitrary dimension. I construct three local arcs with prescribed pairwise distances and glue them into a smooth embedded nice wire in $`\mathbb R^{14}`$. The triangle perimeter on the arcs is a constant plus a positive multiple of $`(u+v+w)^2`$. This yields a whole open set of returning directed chords, with a strictly positive invariant area density.

The example is in dimension 14. The proof includes a global check of the short-chord twist through the gluing regions and an exact area formula. The accompanying symbolic calculation is supplementary.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with SymPy. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

M. Bialy, A. Mironov and S. Tabachnikov, Wire billiards, the first steps, https://arxiv.org/abs/1905.13617, in particular Def. 2.5 and the twist-map setting. This construction uses higher codimension. It does not contradict the planar three-period theorem cited in the problem.

Text and data CC BY 4.0. Code Apache-2.0.
