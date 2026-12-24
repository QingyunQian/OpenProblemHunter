# PC-2574 · The sharp slow-control cooling coefficient for a thermal qubit with arbitrary auxiliary memory

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[State-preparation fidelity limit of coherent quantum feedback beyond weak coupling and fast control](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2574)

**Partial result**. Case (i) for a thermal amplitude-damping qubit in the regime of bath relaxation much faster than bounded coherent control, with a finite-ratio bracket.

Writing $`\Gamma`$ for the sum of excitation and decay rates, p for thermal excitation and $`x=g/\Gamma`$, the optimal steady ground population is $`1-p+4px^2+O(x^3)`$. A single damped auxiliary qubit attains the coefficient. The upper bound allows unrestricted trace-preserving quantum operations on arbitrary auxiliary memory.

Partial result. The bath acts on the bare target. The theorem does not optimize a dressed dissipator, settle the full crossover, or equate periodic peak cooling with steady fidelity.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
