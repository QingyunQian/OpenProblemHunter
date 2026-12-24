# [PC-10981 · Three equal qubit slots allow a superposition of differently ordered memory processes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10981)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** Two normalized unitaries of orders CAB and CBA have incompatible signalling directions, yet their linear combination with coefficients $`1/\sqrt2,i/\sqrt2`$ is a valid unitary process. Both summands occupy both routing sectors, including for the same past input.

The argument is in proof.md. The independent tests cover intermediate claims. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Definition and Markovian no-go theorem https://arxiv.org/abs/2008.06205

Process framework https://arxiv.org/abs/2606.19438

Text and data CC BY 4.0. Code Apache-2.0.
