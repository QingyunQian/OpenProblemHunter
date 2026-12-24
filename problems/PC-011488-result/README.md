# [PC-11488 · Re-milestoning can turn an exact second-order affinity into a 125 percent estimate](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11488)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** I derive a word-flux comparison for any order and a conditional relative-entropy criterion for thermodynamic validity. In a nine-state locally balanced ring, deleting one label takes the order-two estimate from exact to 5/4 of the true rate. The sole cycle stays visible and the full observed sequence retains all the dissipation.

The argument is in proof.md. The independent tests cover intermediate claims. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Fixed-order estimators https://arxiv.org/abs/2310.06833

Coarse observations and reversal https://arxiv.org/abs/2412.02675

Single-state milestone theory https://arxiv.org/abs/2606.17033

Text and data CC BY 4.0. Code Apache-2.0.
