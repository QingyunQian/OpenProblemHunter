# [PC-1430 · Exact scheduling gain for a field-mediated oscillator controller](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1430)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** For a fixed four-pass Markov field network with one auxiliary oscillator I determine both finite-horizon optima over bounded passive coupling and bounded detuning. With isotropic heating stronger on the plant, the time-varying advantage is strictly positive exactly after the shortest possible swap time. I also give zero-gain classes and the sharp asymptotic fractional gain.

Exact optima for the specified ideal zero-delay field network and Gaussian tasks. No bound for general topologies is claimed. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Open control problem https://arxiv.org/abs/1304.0819

Series product for Markov field networks https://arxiv.org/abs/0707.0048

Text and data CC BY 4.0. Code Apache-2.0.
