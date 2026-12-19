# PC-313 · Identical thermodynamic histories with opposite record outcomes in a toy macrostate pair

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-313) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

**Partial result.** Two equal-rank low-entropy macrospaces under the same time-reversal-invariant Hamiltonian and the same commuting coarse graining ($XX$-parity and $ZZ$-parity cell counts) exhibit identical distributions of Boltzmann entropy and identical entropy growth histories at all times, yet at the same read time macrostate A yields perfect redundant records for every vector in A while macrostate B yields no records. A subspace concentration bound extends the check to typical states in any specified high-dimensional macrospace.

**Scope and limitations.** This is a partial result, not a full solution to PC-313. What the construction actually shows is that equal low Boltzmann entropy and equal entropy growth do not by themselves imply record formation for an arbitrary choice of macroprojectors and Hamiltonian. Because macrostates A and B differ in the coarse-grained $ZZ$-parity count, the relevant cell correlations are encoded in the macroprojector itself and macrostate A alone already guarantees records for every vector in A; moreover, on the B sector the pointer coupling $\frac{1}{2}\sum_j g_j Z_S(Z_{j1}+Z_{j2})$ vanishes identically because $Z_{j1}+Z_{j2} = 0$ on every `01` or `10` cell. Thus the example does not show that a condition beyond the macrostate is needed, and the question for the physical thermodynamic Past Hypothesis macrostate remains open.

## Reproduction

Run `python3 -I -W error check.py` (or `python3 -O check.py`) in this directory with Python 3.10 or later. Only the standard library is needed. The checks verify the exact single-cell dynamics, sector coupling vanishing on B, and matched flip probabilities and do not verify the entire analytical argument.

## Sources

None found for this problem in earlier submissions. Related published work:

- J. Al-Khalili and E. K. Chen, *The Decoherent Arrow of Time and the Entanglement Past Hypothesis*, [arXiv:2405.03418](https://arxiv.org/abs/2405.03418).
- E. K. Chen and R. Tumulka, *Typical Quantum States of the Universe are Observationally Indistinguishable*, [arXiv:2410.16860](https://arxiv.org/abs/2410.16860).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
