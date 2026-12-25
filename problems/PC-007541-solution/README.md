# [PC-7541 · Plane-wave stability of a four-dimensional generalized causal-set d’Alembertian](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7541)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Existence of a plane-wave stable four-dimensional mean with finitely many causal layers

**Full solution.** Yes. I prove existence by approximating an explicitly stable rational Laplace symbol with finite-layer kernels subject to three exact moment constraints. A uniform lower bound excludes all extra zeros on the closed right half-plane of the square-root variable, and a final common normalization gives the massless wave limit. I give a terminating coefficient selection rule.

This resolves the stated existence question for plane waves of the sprinkling mean. The argument gives no small-layer or minimal-layer bound and does not analyze fluctuations on a single realization.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with SymPy 1.14. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Original operator and stability question https://arxiv.org/abs/1403.1622

Survey https://arxiv.org/abs/1903.11544

Related continuum stability criteria https://arxiv.org/abs/1502.01655

Text and data CC BY 4.0. Code Apache-2.0.
