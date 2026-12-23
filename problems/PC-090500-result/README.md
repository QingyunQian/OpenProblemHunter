# PC-90500 · Online Pauli pivots raise the adaptive rotation lower coefficient to 100/251

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[What is the optimal expected T-count scaling for adaptive Clifford+T synthesis of single and parallel Z-rotations?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90500)

**Partial result**. Worst-angle expected T cost for the single-qubit definition, with an extension to any fixed pure branchwise returned bank.

The lower limit is at least $`100/(251e_B)`$, where $`e_B`$ is Titov's multiplier-field degree. In particular the catalyst-free bound increases from $`25/63`$ to $`100/251`$. The new estimate is a weighted collision inequality for adaptive stabilizer readout, without a sum over possible exceptional site sets.

The improvement concerns the lower bound. Optimality, a matching synthesis algorithm and joint limits in the number of rotations remain open.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
