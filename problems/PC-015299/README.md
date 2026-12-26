# PC-15299 · A Boolean oracle barrier for adaptive QXC reductions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15299) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

I prove a Boolean black-box separation. Even allowing coherent access to the bits and quantum memory, adaptive classical calls to arbitrary valid QXC estimates cannot efficiently approximate all positive fixed-input acceptance probabilities to relative error 1/8 in the relativized setting.

The argument rules out a class of reductions for the harder direction. It constructs a coupled family of valid dyadic answers and bounds the average change across a hypercube edge by a polynomial times 2^(−n/2), while relative estimates recover exact weight and hence parity.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

The explicit gate-list equivalence remains open. The estimate interface is classical and repeatable. The lower bound does not address coherent access to a distinguished choice of estimate.

## Sources

[Unique witnesses and QXC](https://arxiv.org/abs/2410.23811), [quantum partition functions](https://arxiv.org/abs/2110.15466), [open problem on approximate counting](https://tcsopenproblems.com/problem/12). The oracle comparison here concerns a different target from separating QMA and QXC.
