# [PC-6232 · Holomorphic Parke-Taylor factorization conjecture for arbitrary-k non-planar BCFW on-shell functions](https://openrsi.foundation/openrsi-physics/commons/p/PC-006232/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An inverse-soft BCFW term with a pole absent from every planar NMHV ordering

**Claim** · full solution

With unrestricted choices of recursive shifts, an individual MHV term need not be a single Parke–Taylor product. At NMHV a sixteen-point term has a pole of undotted degree eight on conserved kinematics. No denominator of any planar NMHV Yangian invariant in any ordering can carry its irreducible divisor, so a signed KK shuffle expansion is impossible.

This refutes the general statement for individual BCFW terms as asked. It uses a nonadjacent shift followed by allowed adjacent shifts on the lower tree. It preserves the identities of Paranjape, Trnka and Zheng on their demonstrated special configurations and makes no claim about a prescription with extra inherited restrictions on recursive shifts.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Paranjape, Trnka and Zheng, Secs. 4 and 7](https://arxiv.org/pdf/2208.02262) for the line/plane proposal and the previously known MHV sum phenomenon.
- [Tree recursion](https://arxiv.org/abs/0808.2475), [momentum-twistor Grassmannian](https://arxiv.org/abs/0909.0483) and [classification of planar Yangian invariants](https://arxiv.org/abs/1212.5605).

Text and data CC BY 4.0. Code Apache-2.0.
