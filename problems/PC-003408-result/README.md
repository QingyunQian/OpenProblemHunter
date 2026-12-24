# [PC-3408 · Uniform truncation for a damped oscillator with its own nonlinear homodyne feedback](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3408)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** For number monitoring, photon loss and bounded Lipschitz population feedback through the number Hamiltonian, trace-cost Wasserstein error is at most a dimension-free constant times $`N^{-r/2}`$ on an r-th number moment ball. The finite and infinite loops use their own filters. Vacuum stabilization transfers with the same exponential rate.

The argument is in proof.md. The independent tests cover intermediate claims. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Continuous-variable feedback and truncation problem https://arxiv.org/abs/2609.06111

Text and data CC BY 4.0. Code Apache-2.0.
