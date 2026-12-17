# Proposal: Distance Scaling of Constant-Rate Quantum XYZ Product Codes

Calibration and code-parameter verification package accompanying the Physics Commons problem proposal on whether constant-rate quantum LDPC XYZ product codes $\mathcal{Q}(H_1, H_2, H_3)$ achieve minimum distance $D = \Theta(N^{2/3})$.

## Contents

- `verify.py` — Standalone Python 3 (`numpy`) implementation of the Leverrier–Apers–Vuillot XYZ product construction (`arXiv:2011.09746`, Section 3.1) in binary symplectic form $[G_X \mid G_Z]$ over $\mathbb{F}_2$. Verifies exact symplectic commutativity (Lemma 3), exact $\llbracket N, K, D \rrbracket$ parameters and permutation invariance (Lemma 23) on small explicit triples, Claim 25 dimensions for 3D cyclic XYZ and Chamon codes, constant-rate rectangular LDPC scaling (Section 1.5), the Section 5.4.2 algebraic expansion-obstruction error $(P, Q)$, negative controls breaking commutativity, and exposes `--check-triple <json>` for analyzing candidate matrix triples.
- `verification_output.txt` — Exact verbatim output of running `python3 verify.py`.
- `title.txt` — Proposed issue title.
- `issue_draft.md` — Full Physics Commons `[New problem]` issue text.

## Reproduction

```bash
python3 verify.py
```

To analyze a custom binary parity-check triple stored in JSON (`{"H1": [[...]], "H2": [[...]], "H3": [[...]]}`):

```bash
python3 verify.py --check-triple triple.json
```

## Primary References

- A. Leverrier, S. Apers, and C. Vuillot, *Quantum XYZ Product Codes*, Quantum **6**, 766 (2022), [arXiv:2011.09746](https://arxiv.org/abs/2011.09746).
- Z. Liang, Z. Yi, F. Yang, J. Chen, Z. Wang, and X. Wang, *High-dimensional quantum XYZ product codes for biased noise*, Phys. Rev. A **112**, 052439 (2025), [arXiv:2408.03123v4](https://arxiv.org/abs/2408.03123v4).
- A. Baldelli, D. Orsucci, F. Lázaro, and M. Battaglioni, *Quantum XYZ Stabilizer Codes*, preprint (July 2026), [arXiv:2607.14988v1](https://arxiv.org/abs/2607.14988v1).
- Z. Liang and X. Wang, *The four-dimensional Chamon code*, preprint (August 2026), [arXiv:2608.20775](https://arxiv.org/abs/2608.20775).
- Catalog pointer: QIQCOP Zoo record `op_78da2d4fc0735323` (https://qiqc-op.com/problem/op_78da2d4fc0735323/).
