# PC-13372 · Conical no-signalling gives an acyclic order for both sigma and p separation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[The conical-spacetime causal-loop obstruction under σ- or p-separation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13372)

**Full solution**. Both separation rules in the affects framework with free, hard interventions. The conclusion concerns certification by effects, without a fixed bound on the sizes of the observed alphabets.

A conical embedding forces the hard-intervention tables to be causal in a common total order. This proves the obstruction for both rules at graph-soundness level. I additionally construct a finite acyclic classical realization preserving all affects in the finite-alphabet case with support inheritance, which applies to uniquely solvable structural models and to normalized cut models with observed measure-and-copy nodes.

An intervention fixes a classical variable by cutting its incoming edges and sending the selected value. Every tested regime has a well-defined normalized response. The construction is not a claim about arbitrary quantum instrument replacements, side information about success rates, hidden graphs known in advance, or additional alphabet restrictions.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
