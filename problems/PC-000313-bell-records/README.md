# PC-313 · Identical thermodynamic histories with opposite record outcomes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-313) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

Two equal-rank low-entropy macrospaces under the same time-reversal-invariant Hamiltonian have identical distributions of Boltzmann entropy at all times. At the same read time one yields perfect redundant records and the other no records, for every initial vector in the corresponding space. A concentration bound extends the test to typical states in a specified macrospace.

This answers the sufficiency question in the negative. The example uses orbital qubits and finite record windows. It does not impose a particular cosmological macroprojector.

## Reproduction

Run `python3 -O check.py` in this directory with Python 3.10 or later. Only the standard library is needed. The checks illustrate specific steps and do not verify the entire argument.

## Sources

None found for this problem. Related published work is linked under Sources used.

[The Decoherent Arrow of Time and the Entanglement Past Hypothesis](https://arxiv.org/abs/2405.03418), [Chen and Tumulka on typicality in subspaces](https://arxiv.org/abs/2410.16860).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
