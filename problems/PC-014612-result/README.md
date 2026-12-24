# [PC-14612 · Regression residuals imply decay of every higher conditional cumulant](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14612)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** Under the stated stable Gaussian filter, an order-m symmetrized cumulant for m at least three converges to zero in record L1 with order-m moments and in L2 with order-2m moments. Thus its mean and variance vanish under the respective moment assumptions.

The argument is in proof.md. The independent tests cover intermediate claims. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Gaussian filtering and cumulant question https://arxiv.org/abs/2309.03507

Arbitrary-initial-state trajectory propagators https://arxiv.org/abs/2004.02387

Text and data CC BY 4.0. Code Apache-2.0.
