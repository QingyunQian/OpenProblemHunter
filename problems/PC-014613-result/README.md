# [PC-14613 · Stable backward homodyne effects Gaussianize in record moments](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14613)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** After scalar compensation the adjoint evolution is an ordinary linear filter with reversed Hamiltonian and adjointed jumps. Its covariance converges in L1 to the specified Riccati limit and every higher cumulant has vanishing mean and variance with finite moments of the corresponding orders.

The law is the effect-induced one in the question. The regression lemma is shared with the forward problem. A variance at order m uses moments through order 2m.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Retrodictive homodyne effect equation and cumulants https://arxiv.org/abs/2309.03507

Linear diffusive trajectory propagators https://arxiv.org/abs/2004.02387

Text and data CC BY 4.0. Code Apache-2.0.
