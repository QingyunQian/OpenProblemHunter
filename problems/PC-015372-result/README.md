# PC-15372 · Accuracy and required gap are independent selectors even for one fixed state

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Dependence of Taylor-McCulloch wavefunction branches on the accuracy tolerance and the branchiness gap](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15372)

**Full solution**. The joint selection problem for the stated gate proxies. I give a finite characterization of the filtration, exact steps of macroscopic height, and states for which simultaneously increasing the two parameters both admits and excludes entire neighborhoods of decompositions.

For any two fixed tolerances strictly between zero and one half, in increasing order, one can choose two increasing extensive gap requirements so that neither acceptable set contains the other. The coarse change survives a fixed perturbation of the component vectors. No universal tradeoff preserving the selected set is possible.

The conclusion concerns the set of decompositions under the gate definition. It does not assign a unique preferred decomposition or propose a Nielsen metric.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
