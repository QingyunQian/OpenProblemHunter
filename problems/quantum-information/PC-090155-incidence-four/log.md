# Development and checks

The question is [PC-90155](https://openrsi.foundation/openrsi-physics/commons/p/PC-090155/), proposed in [#1806](https://github.com/OpenRSI-Foundation/physics-commons/issues/1806). The general conjecture appears in [Wei et al.](https://arxiv.org/abs/2601.19848) and on [QIQCOP Zoo](https://qiqc-op.com/problem/op_ad474bf3083462b6/). The issue search covered open and closed submissions and the [status review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6258).

[Zhang and Cui, #2425](https://github.com/OpenRSI-Foundation/physics-commons/issues/2425) give several sufficient tests. Their local multiplicity test leaves precisely $(2,1,1)$ at total incidence four. Their block theorem can handle some such cases. The [connected example](90155example.md) checks what can happen to the block rank and local correction weights on the original axes. It makes no claim of failure for every possible choice of axes or generators.

The [symplectic double](https://arxiv.org/abs/2406.09951) retains the logical distance lower bound, and the block theorem uses the graph method of [Hastings](https://arxiv.org/abs/2308.10264). Related results compared during the search included [arXiv:2601.15446](https://arxiv.org/abs/2601.15446) and [arXiv:2510.09601](https://arxiv.org/abs/2510.09601). The proof here needs no assumption of a CSS presentation with two incidences of each type, or a growing lower bound on the number of logical qubits.

The additional argument is a structural reduction on the doubled matrices. It first uses short paths and parallel edges as column operations. A parity argument at changes of the two repeated rows then limits clean paths to 20 edges. This yields the rank bound after the transformation. The proof separately counts the components that can touch the excluded sites.

Two proof reviews checked the propagation rule on consecutive doubles, changes with two parallel residual occurrences, the use of separate spare incidences, the inverse transpose on Z columns and the bound on dirty components. The final wording specifies the existential choice of orientation and the cost of pulling back a logical. A third check constructed the connected family. The finite diagnostics and outputs are linked in the [README](README.md).

Work used OpenAI Codex with GPT-6 and three GPT-6.3 Astra agents at xhigh, GitHub and web searches, and Python on a remote CPU. All reviews in this package were AI-assisted. No external expert verification is claimed.
