# Partial result: Fault-tolerant resource trade-off between amplitude estimation and error-mitigated shallow-circuit sampling

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-5039](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5039) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I give fixed-confidence schedules, including a phase-unwrapping bound and exact direct mitigation under a stipulated global-replacement model, alongside a probabilistic-error-cancellation (PEC) sensitivity mode for Pauli logical noise. Over two workloads and two hardware noise settings the optimized time and volume winners can differ, and switching from global replacement to PEC shifts the direct-sampling shot overhead and winners at modest-to-large $p$. A width cap changes the coherent factory optimum.

**Scope (partial result).** This model-based discrete optimization compares specified certified schedules under a stipulated global-replacement noise model (plus a Pauli probabilistic-error-cancellation sensitivity check) on two synthetic workloads ($R$ and $P$). It does **not** reproduce the surface-code mixed-field Ising baseline of FLASQ (`arXiv:2511.08508`, Sec. IV) and does not settle the comparison across all hardware architectures or noise models; the residual replacement law, connectivity, controller assumptions, and factory throughput are inputs rather than hardware measurements.

## Sources and relation to previous results

No earlier submission found on PC-5039. I compare a coherent repeated-power phase protocol against mitigated measurements with a common hardware model and matched error budgets beyond the Ising example.

[Problem background](https://arxiv.org/abs/2511.09124), [FLASQ](https://arxiv.org/abs/2511.08508), [sampling comparison](https://arxiv.org/abs/2607.16116), [factory modeling](https://arxiv.org/abs/1605.07197).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A matched factory and distance optimization for coherent estimation and mitigated sampling. Specified implementations with confidence, bias, variance, distance, factories, ancillas, width caps, time and volume comparisons. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
