# PC-15820 · Zero and extensive residual entropy on the same local quench, with an obstruction for heavy branches

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Spatial entanglement remaining inside complexity-defined branches](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15820)

**Partial result**. One hand-designed, non-translation-invariant circuit built only from CNOT and SWAP gates exhibiting both zero and extensive residual entanglement across a linear-growth window, together with a general lower bound for heavy branches of a flat-spectrum state. It does not settle how residual entanglement scales in generic or chaotic many-body dynamics.

In a chain of size proportional to $`m`$ the entropy across a fixed cut grows to $`m\log2`$ in a window of $`2m`$ ticks. The minimum good residual is zero throughout. Another good decomposition leaves all but at most one bit. Every branch with weight bounded away from zero must itself retain extensive entropy when the unbranched entropy is extensive.

The scaling is not unique without a branch selection rule. This theorem treats only one hand-designed, non-translation-invariant CNOT-and-SWAP circuit and a general flat-spectrum obstruction; it does not settle residual entanglement scaling in generic or chaotic many-body dynamics (including chaotic time-independent Hamiltonians). Low entropy alone does not bound the number of trajectories required.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
