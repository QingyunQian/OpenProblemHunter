# [PC-11413 · Exact normalization of the local NHIM flux in a four-dimensional standard map](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11413)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A nonzero quartic obstruction to exact NHIM flux normalization

**partial result.** For period one and K₁ = 8, the integrated true flux minus the NHIM profile equals −(769√6/9732096 + 31√2/163840) ξ⁴/(4π²) + O(ξ⁶) for any barrier with the stipulated endpoints. I construct barriers with any prescribed finite differentiability for sufficiently small coupling.

The strict obstruction holds for any supplied smooth barrier in the period-one example. The unconditional construction is C^r for each specified finite r, with a coupling bound depending on r. I leave existence of a C^∞ barrier at one fixed nonzero coupling open and therefore use the conservative partial-result label.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy, SciPy and SymPy. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

- [Partial barriers to chaotic transport in 4D symplectic maps](https://arxiv.org/abs/2210.09863), Eqs. (18), (30) and Appendix C.
- [Dissertation on chaotic transport and partial barriers](https://d-nb.info/1231917393/34).
- Berger and Bounemoura, [Persistence of normally hyperbolic submanifolds](https://arxiv.org/abs/1109.3280), Corollary 2.2.

Text and data CC BY 4.0. Code Apache-2.0.
