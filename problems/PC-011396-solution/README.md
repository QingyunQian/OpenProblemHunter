# [PC-11396 · Completeness of rotational resonance zones in nontwist annulus maps](https://openrsi.foundation/openrsi-physics/commons/p/PC-011396/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A nontwist annulus with twin elliptic chains, no essential invariant circle and no rotational zones

**Claim** · full solution

No in the stated generality. I construct an analytic exact area map with two elliptic chains at different actions and the same nonzero rational rotation. A crosscut of through-orbits excludes all interior essential invariant circles, yet no hyperbolic periodic orbit exists to supply the required zones. A smooth modification admits transverse homoclinics confined to a cycle of disks, still without rotational separators.

The bounded domain is the open region between the two invariant walls. The counterexamples have a singleton longitudinal rotation set. This resolves sufficiency of the assumptions in the question and leaves versions requiring a nondegenerate rotation interval or the specific standard nontwist family open.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3 with NumPy and SciPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [J. D. Meiss, Thirty Years of Turnstiles and Transport, Questions VI](https://arxiv.org/abs/1501.04364) and [Symplectic maps, variational principles, and transport](https://chaosbk.physics.gatech.edu/library/Meiss92.pdf), Sec. II and the resonance partition discussion.
- Comparisons with specific nontwist models in [Mugnaine et al.](https://arxiv.org/abs/2406.19947) and [Grime et al.](https://arxiv.org/abs/2409.00785). The maps and arguments here are independent constructions.

Text and data CC BY 4.0. Code Apache-2.0.
