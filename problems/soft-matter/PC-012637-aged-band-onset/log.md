# Research log for PC-12637

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the two loading protocols before and after exhaustion of a stored structural contribution. An independent integration checks the interval in which only one layer flows.

## Verification

The creep threshold is computed from first passage, not assigned by the flow curve. The bulk strain bound closes the rate-controlled argument. Auxiliary quadrature and a time step check use the same excess and layer parameters.

## Scope

This answers the model option. The layer is selected by a small imperfection in exhaustion strain. The model predicts neither the spontaneous band width nor the behavior of a particular laboratory paste. The band under stress control eventually spreads.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-012637/)

- [Creep and preparation motivation](https://arxiv.org/abs/2312.14278)
- [Different preparation protocol for comparison](https://arxiv.org/abs/2501.17952)
