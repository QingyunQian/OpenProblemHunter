# PC-2705 · An exact Hermitian Neel tower from reversible path weights with exponentially local corrections

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Closure of recursive broken-Lie-algebra perturbations to an exact representation in scarred spin chains](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2705)

**Full solution**. Existence of a uniformly summable sequence of local root corrections with exact closure on the N+1 Neel tower. I give an explicit coefficient prescription in a resolved local commutator basis. This does not assert that every numerical choice of coefficients converges.

I construct a translation-invariant Hermitian single-flip deformation of PXP. At each flippable site its physical amplitude is between 1 and $`\sqrt{3/2}`$. The interaction has an exponential tail uniform in ring size. Its exact invariant tower is spin $`N/2`$ and gives perfect transfer between the two Neel states and perfect returns. The proof uses the forward and reverse probabilities of a uniformly chosen legal flip ordering.

Uniformity refers to the summable interaction norm, with an explicit tail below. No convergence of the total extensive operator in absolute norm uniformly in volume is assumed. The particular finite-order optimizer used in numerical studies has no uniquely specified tie-breaking rule in the problem.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
