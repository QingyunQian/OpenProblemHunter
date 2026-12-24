# [PC-14016 · Fundamental theorem for site-dependent higher tensor network states on the square lattice](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14016)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A seven-site local fundamental theorem for nonuniform higher tensor networks

**Full solution.** I prove the site-dependent analogue with full-support boundaries, no zero rows or columns, local cyclicity and cocyclicity on A, and the two local path-space dimension inequalities. Translates of a fixed list of shapes with at most seven sites suffice. There is a unique face relabeling and a unique boundary-preserving gauge per bond in block coordinates, with no period or uniformity assumption.

The statement compares actual amplitudes at the same placements. The test patches must be available at every location under consideration. Neither translation invariance nor global tensor injectivity is imposed.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with SymPy. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Delcamp and Kjær, higher tensor networks, open boundary conditions, Theorem B and Section 3 https://arxiv.org/abs/2611.12658

Text and data CC BY 4.0. Code Apache-2.0.
