# PC-10428 · Spin-dependent symbolic scars and a periodic interferometer with matched initial population

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10428) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9797#issuecomment-8159484488) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/063587fae701b74cbe2ea3f683ba1c71f4f30d39/problems/PC-010428)

**Partial result.** A pair of spin-conditioned shifts has unequal edge singular values and a half atom at the zero symbolic orbit in the limiting position marginal. Its one-step path contrast differs from that on the uncoupled eigenstate. An eight-step population trace separates this example from a regular localized interferometer with the same initial population and nonzero coherence response.

A two-state symbolic model with conserved spin. No validation on a molecular Hamiltonian, universal chaos classification or identification of the two blocks with the same classical map is claimed.

## Revision

Replaced the removable dressing and the permutation control. Both comparisons are now between explicitly specified models and preparations.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 and NumPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B spin.py
```

[Output](verification_output.txt). For k=3 through 7 check both eigenvectors, contrast and spin purity. The second table at k=5 lists step, coherent and dephased scar probabilities, then the same pair for the regular control.

## Sources

[Molecular quantum chaos](https://pmc.ncbi.nlm.nih.gov/articles/PMC9857761/), [Walsh baker eigenstates](https://arxiv.org/abs/math-ph/0512052), [nonadiabatic energy flow](https://doi.org/10.1073/pnas.2221690120).

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9797#issuecomment-8113216408) gives the cyclic relay counterexample and identifies the earlier product eigenstate and the half-scar literature.
