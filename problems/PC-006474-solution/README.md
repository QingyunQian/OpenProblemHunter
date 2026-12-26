# [PC-6474 · Non-perturbative connection between large-field superspace regularity and small-field fluctuation suppression](https://openrsi.foundation/openrsi-physics/commons/p/PC-006474/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An exact regular outgoing Wheeler–DeWitt packet with negative small-field curvature

**Claim** · full solution

For m/H = √5/2 and any allowed mode number, I construct an even finite outgoing solution of the full constraint with K(a)/a tending to −3H along a geometric sequence. A backward energy estimate lifts a two-channel asymptotic expansion to an exact solution and controls the field derivatives needed for this limit.

Outgoing is tested in flux norm at large scale factor, with zero flux at infinite field. The wave extends smoothly to zero size. There is no separate choice of injected state, vacuum or Robin data there.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Tunneling wave function](https://arxiv.org/abs/1808.02032), [backreaction and massless conformal case](https://arxiv.org/abs/1812.08084) and [perturbative nonminimal coupling](https://arxiv.org/abs/1903.11736).
- [On quantum creation of a toroidal universe, Sec. 2.2](https://arxiv.org/pdf/2508.08747) for the distinction between boundary regularity and a Gaussian condition.

Text and data CC BY 4.0. Code Apache-2.0.
