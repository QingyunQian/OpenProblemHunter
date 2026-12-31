# PC-91518 · Finiteness at every positive loss and logarithmic to polynomial bounds on the list size

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[How many shared resource states suffice for nearly reversible exchange of three-qubit entanglement?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091518/)

**Partial result**

For all sufficiently small $\delta>0$ I obtain $c\log(1/\delta)\le m(\delta)\le C\delta^{-12}\log(1/\delta)$ with absolute positive constants. In particular a finite list exists at every positive tolerance. Only three-qubit resources are needed for the upper bound, with product factors allowed.

The bounds do not match. The upper bound is a deterministic asymptotic construction, with no initial shared resource. The lower bound uses the profile and formation inequality of Gu, Wang and Qiu.

## Reproduction

The proof in [solution.md](submission/solution.md) is analytical. Run `python3 verify.py` in `submission/` for independent exact checks of finite grid and binomial identities used in the argument. These examples play no role in taking the limits.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091518/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15276)

[Open question, §12](https://arxiv.org/html/2612.23769) · [Gu, Wang and Qiu, §§S4.2, S6.3](https://arxiv.org/html/2612.22293) · [State merging](https://arxiv.org/abs/quant-ph/0505062) · [Entanglement of assistance](https://arxiv.org/abs/quant-ph/0505038) · [Entanglement combing](https://arxiv.org/abs/0907.4757) · [Small-angle gate implementation](https://arxiv.org/abs/quant-ph/0007057)
