# PC-3609 · A current-vertex calculation of the two-pair loss inside a negative-permittivity hypergap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Intrinsic optical losslessness in a metal with negative permittivity](https://openrsi.foundation/openrsi-physics/commons/p/PC-003609/)

**Partial result**

In an anisotropic screened one-band model the leading two-pair contribution to Im εxx at 0.52 eV is 0.000531 ± 0.000010 (integration SE, 20 meV bin) with a bare real part −5.11. This includes momentum transfer modulo the lattice and separates two-pair loss from a bounded-disorder edge and a specified multiphonon envelope.

A perturbative model calculation. The putative band isolation, screening and sideband law are inputs. The stability of a realizable crystal and a bound on the full interacting loss remain open.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003609/)

[Hypergap band design](https://l01.iphy.ac.cn/linglu/pdf/2025_Hypergap_conductor.pdf), [discussion of residual absorption and negative permittivity](https://arxiv.org/pdf/2605.24738).
