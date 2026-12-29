# PC-11066 · Spacelike gluing and compact interior graviton pairs on a collapse slice

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011066/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Use smooth Cauchy data and retain the edge transformations until the two sides are matched. The physical Weyl algebra is a subquotient of the two extended algebras, with an explicit positive Hilbert completion. A local differential-operator argument produces a compact canonical pair of purely gravitational perturbations inside any interior patch. Its displacements can change the state with exactly the same exterior restriction, edge jets and linear charges. The argument covers minimally coupled scalar matter on an arbitrary smooth one-ended collapse slice. The leading semiclassical extension treats conserved expectation-value sources. No nonlinear factorization or preferred vacuum is assumed.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

- [Haco, Hawking, Perry and Strominger](https://arxiv.org/abs/1810.01847), [Donnelly and Giddings](https://arxiv.org/abs/1805.11095), [Giddings and Weinberg](https://arxiv.org/abs/1911.09115) and [dressing obstructions](https://arxiv.org/abs/1607.01025) frame the physical question and the restrictions beyond linear order.
- [Donnelly and Freidel](https://arxiv.org/abs/1601.04744), [Fewster and Hunt](https://arxiv.org/abs/1203.0261) and [Khavkine](https://arxiv.org/abs/1805.03751) give antecedents for edge modes, presymplectic quantization and gauge-invariant differential operators. The argument here uses direct ADM jet matching and proves nonzero local brackets by a rank estimate on the gravitational rows.

Text and data CC BY 4.0. Code Apache-2.0.
