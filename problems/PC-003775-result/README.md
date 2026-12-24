# PC-3775 · A gapped flux doublet with exponential and superexponential splitting at the same power

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Universality versus operator-detail sensitivity of ground-state splitting in long-range topological qubits](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3775)

**Full solution**. Construct a common finite-range one-dimensional Hamiltonian with a protected doublet and different splitting laws for two translated symmetric operators.

For every fixed $`0<\alpha<1`$ and small fixed positive coupling the two log splittings are $`-\Theta(L)`$ and $`-(1-\alpha)L\log L+O(L)`$ on the same rings. The gap above the pair is at least 1/2.

The finite-range Hamiltonian has a pinned defect. The second choice includes an identity component, so the nonsummable tail creates a growing local field. Both are permitted by the written assumptions. This does not address a version imposing a homogeneous defect-free H0 or subtracting the induced one-body term.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
