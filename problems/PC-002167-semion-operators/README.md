# PC-2167 · Exact length-changing spinon fields from Jack seeds and symmetric insertion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2167) · [Proof](proof.md) · [Checks](check.py) · [Output](check.txt)

We construct nonlocal, spin-covariant rectangular operators directly in lattice spin coordinates at all lengths. For each dressed slot we give both adjoint maps and an occupation projector. Products generate the full motif multiplets, including lower total-spin descendants. Both energy and momentum are additive over the occupied slots with their finite-size offsets. The construction uses finite polynomial operations and spin rotations, with no input eigenbasis or spectral diagonalization.

The fields are global and can be expensive. The semion rule is the exclusion and momentum-spacing rule in the question. We make no claim of quasi-locality, a state-independent canonical exchange phase, or unit overlap of local site insertion.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B -O check.py` with NumPy on Python 3.10 or later. In units of J times pi squared divided by L squared, the comparison is against the pairwise lattice Hamiltonian. The implementation uses rational monomial coefficients followed by numerical root evaluation and orthonormalization. This is a finite-size check of the analytic argument.

## Prior work

No earlier solution for PC-2167 was found. Talstra and Strong studied real-space insertion. The exact motif modules, Jack seeds and Yangian descendants are prior work. Here we connect different lengths by spinor maps with a specified normalization, exchange and number algebra.

[Exact motif modules and Jack states, §§2.2–2.4](https://arxiv.org/abs/2606.20168) · [Total spin and rapidity generators, Eqs. 3–4](https://arxiv.org/abs/0711.1531) · [Talstra and Strong](https://arxiv.org/abs/cond-mat/9704001) · [Haldane–Shastry transport](https://arxiv.org/abs/2407.08727) · [Microscopic operator question](https://arxiv.org/abs/2609.03018).

[Work log](log.md) · [Selected records](trace/commands.jsonl)

Text and data under CC BY 4.0, code under Apache-2.0.
