# PC-1472 · Testing the full local algebra against periodic multipole shifts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1472) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

Pair periodic shifts with the compressed algebra of all symmetry-breaking local operators. A symplectic rank formula counts invisible quantum pairs and a local-generation condition certifies stability. The triangular clock realizations have no such pair even with many fractal shifts, while the cubic code passes the finite-strength stability test.

This is a diagnostic on the specified Higgsed effective theory. It uses the existing commuting-projector stability theorem. Excitation shapes alone do not specify the ultraviolet constraints.

## Reproduction

Run `python3 -O check.py` in this directory with Python 3.10 or later. Only the standard library is needed. The checks illustrate specific steps and do not verify the entire argument.

## Sources

None found for this problem.

[Multipole algebra](https://arxiv.org/abs/1812.05104), [Pauli modules](https://arxiv.org/abs/1204.1063), [stability theorem](https://arxiv.org/abs/1001.0344).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
