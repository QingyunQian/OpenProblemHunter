# PC-2995 · An error budget for simultaneous laser depletion and photon counting

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2995) · [Argument](proof.md) · [Work log](log.md) · [Checks](check_output.txt)

A common mode basis for the pulse and its radiation admits a displacement driven by the evolving current. A weighted equation residual bounds errors in both the mean-field energy loss and the full outgoing photon spectrum including interference. An overlapping source example has loss 15 and final photon count 2 in a single mode.

Finite-volume, finite-matter and finite-mode Dirac regulator. Tractability depends on residual occupation and matter complexity. The bound covers photon truncation, not a continuum extrapolation.

## Reproduction

Run `python3 -O check.py` in this directory with Python 3.10 or later. Only the standard library is needed. The checks illustrate specific steps and do not verify the entire argument.

## Sources

None found for this problem.

[Coherent backgrounds](https://arxiv.org/abs/1709.10085), [coherent-state boundary conditions](https://arxiv.org/abs/2512.21122).

## License

Text and data are under CC BY 4.0. Code is under Apache-2.0.
