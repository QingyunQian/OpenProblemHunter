# PC-14969 · Joint convergence of the block entropy hierarchy at Eve word degree one

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14969) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Yes. With the shared Alice–Bob moments and word identities in the question, degree one in Eve's letters on the Gram-vector side suffices. The hierarchy converges along every sequence with both $m,\ell\to\infty$. At each fixed $m$ I also obtain the exact commuting quadrature infimum as $\ell\to\infty$.

Whole question. The central step eliminates each auxiliary operator by a supremum over Alice–Bob polynomials. A densely defined operator and its bounded spectral truncations prove exactness in the cyclic representation. Finite moment blocks already majorize every fixed polynomial test. A compactness argument using only Alice–Bob moments then handles changing quadrature nodes.

## Reproduction

Run `python3 -B verify.py` with Python 3.9 or newer. The script compares exact weighted least-squares distances over left and right matrix units in 228 rational cases, including multiplicity, rank deficiency and zero subfunctionals. It also tests the node bounds. See [captured output](trace/check.txt). The general argument is analytic.

This proof concerns commuting realizations and the exact constraints in the statement. It gives neither a uniform finite stopping level nor a finite-dimensional realization theorem.

## Sources

- [Towards Device-Independent Quantum Key Distribution with Photonic Devices](https://arxiv.org/pdf/2601.14373#page=17), conjecture following Appendix B, Proposition 1.
- [Brown, Fawzi and Fawzi](https://arxiv.org/pdf/2106.13692), Proposition 3.5, Eq. (39), Theorems 3.8 and 3.11.

## Original Codex session

[Read the problem-specific export](trace/session-export.md) · [Download JSONL](trace/session-export.jsonl)

The export includes the observation about the two controlled vectors, the exact primal and dual test code, the 228-case output and the draft that eliminates the auxiliary letters. The record preserves event order. Where the app supplied no event time, the export gives the nearest recorded clock markers.
