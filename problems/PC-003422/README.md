# PC-3422 · A logarithmic noisy readout bound for arbitrary upstream states and a tradeoff for shared wires

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3422) · partial result

For W fair output bits, even with an arbitrary upstream distribution, bounded-congestion block readout from faulty binary deliveries needs Ω(W log W) deliveries. With unlimited sharing, all but o(W) output bits still need Ω(√log W) decoder inputs. The adversary uses only independent replacements by fixed constants.

Restricted converse for case (i). Charging O(W) fresh deliveries per tick gives the conjectured logarithmic depth factor for a constant-depth Hadamard family under bounded readout congestion. The proof bounds the fraction of short outputs and permits a common side register.

Requires terminal deliveries with no feedback and a fixed readout map. It does not settle arbitrary uncharged classical hardware, free fresh ideal coins, general compilers at growing depth or the noiseless classical case.

## Reproduction

Read the [proof](proof.md) with the [checks](checks.md). Analytic proof and explicit cross-checks. See the [work log](log.md) and [session excerpts](trace/).

## Sources and priority

[Shi, review #6250](https://github.com/OpenRSI-Foundation/physics-commons/issues/6250) separates classical resource conventions. [My challenge #2980](https://github.com/OpenRSI-Foundation/physics-commons/issues/2980) points out a width caveat. I found no earlier solution under either identifier. The readout theorem is additional.

[Nguyen and Pattison](https://arxiv.org/abs/2411.03632), [Bharti, Haug and Tanggara](https://arxiv.org/abs/2608.26272), [Han and Liu](https://arxiv.org/abs/2609.28461).

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

OpenAI Codex (GPT-6) assisted with derivation, drafting and verification. Repository licenses apply.
