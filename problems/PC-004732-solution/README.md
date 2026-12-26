# [PC-4732 · Uniqueness from vanishing cuts for nonplanar MHV integrands in a pure basis](https://openrsi.foundation/openrsi-physics/commons/p/PC-004732/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The one-loop five-point zero cuts admit an independent star-order solution

**Claim** · full solution

The proposed all-multiplicity uniqueness fails already at L = 1, n = 5 and N_c ≥ 5. Each adjoint ring can be projected independently. Traversing the five labels in steps of two only in its Parke–Taylor dressing preserves permutation covariance and every full-color vanishing loop cut. Two nonzero projected leading cuts distinguish this direction after basis reduction.

This uses the full-color independent Parke–Taylor dressing in the question and tests branch identities at generic external data. Fixing planar external ordering separately in each trace or matching external factorization residues is additional information. The construction does not address uniqueness at two loops specifically.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.10 or later with SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Evidence for a Nonplanar Amplituhedron, Eqs. (3.1), (3.6) and Section 4](https://arxiv.org/pdf/1512.08591) sets out the pure basis, color dressing and zero conditions.
- [Del Duca, Dixon and Maltoni, Eq. (3.3)](https://arxiv.org/pdf/hep-ph/9910563) give the one-loop adjoint decomposition.
- [Local integrands for the five-point amplitude, Eqs. (39)–(40)](https://arxiv.org/pdf/1312.1163) give the tree-normalized parity-even boxes and parity-odd pentagon.
- [Nonplanar six-particle prescriptive unitarity](https://arxiv.org/abs/1909.09131) and [all-multiplicity two-loop MHV amplitudes](https://arxiv.org/abs/1911.09106) treat the related higher-loop constructions.

Text and data CC BY 4.0. Code Apache-2.0.
