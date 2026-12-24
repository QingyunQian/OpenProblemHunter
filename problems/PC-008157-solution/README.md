# [PC-8157 · Convergence of periodically restarted walk-tree bounds for hard squares](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8157)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A uniform gap for both periodically restarted hard-square trees

**Full solution.** Neither sequence converges to the hard-square singularity. The question of a different limit is left open. For every positive depth the admissible fixed-point bounds are at most 0.115 for every fixed compass ordering and every fixed relative ordering with arbitrary root order. Independently, a 23-state certificate gives $`\lambda_c\ge0.117`$. The obstruction compares the first nine levels of a block with its last seven levels on a straight ray.

The checker uses only integer arithmetic. The root really is restarted with all four children, as in Example 8.8. The proof distinguishes admissible effective weights from rational continuation past a pole.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

A. D. Scott and A. D. Sokal, https://arxiv.org/abs/cond-mat/0309352, Algorithm T, Sec. 6 and Example 8.8 (the periodic supertree proposal).

D. Achlioptas and K. Zampetakis, https://arxiv.org/abs/2111.08837, for self-bounding walks and a stronger lattice lower bound in Table 1. The gap here includes an independent small lattice certificate.

Text and data CC BY 4.0. Code Apache-2.0.
