# PC-13371 · Binary alphabets cannot add loop certificates under observed d-separation soundness

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Causal-loop certification with binary observed variables](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13371)

**Full solution**. The complete present and absent affects pattern, with the graph–distribution linking rule in the question, including hard-intervention and augmented switch graphs.

No such pattern exists under the stated soundness criterion. An order is compatible with an acyclic graph exactly when every singleton intervention leaves the joint earlier marginal unchanged in every fixed intervention context. The absence tests transfer this order from any unrestricted witness to the binary table while preserving that entire table.

This concerns the stated graph soundness framework, which allows unobserved systems and fine tuning. Implementability by a classical structural model with fixed response functions is a stronger requirement. The result does not assert that equivalence.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
