# PC-90672 · A limiting cluster law and an exact collision criterion below the Quantum Sun norm barrier

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Poisson level statistics of the Quantum Sun model for every coupling below the avalanche threshold α = 1/√2](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90672)

**Partial result**. Milestone 1, $`0<\alpha<1/2`$, all admissible baths. I obtain the limiting Laplace functional without any gap hypothesis. Identifying it with unit Poisson for every noncommuting bath is still open.

The conditional limit is a Poisson process of clusters with multiplicities at $`x`$ and $`-x`$, mixed over the disorder. Unit Poisson is equivalent to absence of exact limiting collisions in every finite signed family driven by common subsequent signs. This includes a sufficient finite-size criterion involving both differences and sums, and proves (P) for all commuting baths in this range.

This is an annealed convergence theorem with a random limiting intensity measure on marks. The conditioning in its proof is on a growing prefix. I do not claim a quenched Poisson law conditional on the entire sample.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
