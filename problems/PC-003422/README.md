# PC-3422 · Noisy readout with global delivery congestion and a separate unlimited-sharing bound

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3422)

**Partial result.** For W independent fair target bits and arbitrary upstream states, Ω(W log W) faulty binary deliveries are necessary when each delivery feeds a bounded number of outputs across the entire decoder. With unlimited sharing, all but o(W) outputs still need Ω(√log W) inputs.

Terminal readout with fixed wiring and no feedback. The logarithmic depth corollary also charges at most O(W) deliveries per tick.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof and explicit cross-checks. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Shi, review #6250](https://github.com/OpenRSI-Foundation/physics-commons/issues/6250) separates classical resource conventions. [My challenge #2980](https://github.com/OpenRSI-Foundation/physics-commons/issues/2980) points out a width caveat. I found no earlier solution under either identifier. The readout theorem is additional.

[Nguyen and Pattison](https://arxiv.org/abs/2411.03632), [Bharti, Haug and Tanggara](https://arxiv.org/abs/2608.26272), [Han and Liu](https://arxiv.org/abs/2609.28461).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10731#issuecomment-8137637825) · [Revised argument](proof.md)
