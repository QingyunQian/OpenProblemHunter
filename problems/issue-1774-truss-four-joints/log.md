# Derivation and checks for the four-joint threshold

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026 (UTC+8)

This is a selected activity record. OpenAI Codex (GPT-6) assisted with proof development, programming, checking and writing. A native session export is unavailable.

1. Compared the equilibrium and scoring definitions in [proposal #1774](https://github.com/OpenRSI-Foundation/physics-commons/issues/1774) and [the linked verifier](https://github.com/yuema137/physics-commons-tasks/blob/df5bca211c435c2e3e1af9bd97708b49a1cb4e97/tasks/michell-joint-limited/verifier/check.py). The checker requires a strict improvement at k=4 over 46.0286875.
2. Relaxed the bar set to all pairs including zero densities. Reduced the remaining equilibrium equations to one parameter after locating the only additional node. Compared all breakpoints of the absolute-value objective, treated boundary cases, and isolated the minimizing ratio as an algebraic number. See [the proof](README.md).
3. Constructed a rational approximation and checked the proposed verifier on [example/](example/). It returned a valid layout with zero crossings and no improvement flag for four joints. [Output](official.json). This tests feasibility and does not certify optimality.
4. Checked identities and the root bracket with `python3 -IS verify.py`. The [output](verification_output.txt) reproduces the rational bounds. Replayed both checks and compared their outputs byte for byte before posting the supporting evidence.

The claim is confined to the four-joint threshold. Other budgets have not been excluded.
