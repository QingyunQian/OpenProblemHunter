# [PC-3495 · Shared information scaling in sensory populations with adaptive encoding](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3495)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Sharp adaptive half-population law and a universal bounded information loss

**Full solution.** The optimal leading coefficient of log₂ N is min{(1+β)/2, 1} for both population information and shared information. Every leading optimizer attains that shared coefficient. For any allowed encoder the expected gap between full stimulus information and shared information is bounded by a universal constant. I give the fixed-unit posterior resolution and a firing-budget-saturating construction.

Information is for known neuron identities at a fixed split, then averaged or considered in probability over the split. Posterior resolution for all leading optimizers is stated in entropy and geometric mean units. For the explicit construction the root mean posterior variance is also controlled. The proof is analytic.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy 2.2. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Problem motivation and the half-log benchmark https://arxiv.org/abs/2309.13898 (especially Section IV).

Text and data CC BY 4.0. Code Apache-2.0.
