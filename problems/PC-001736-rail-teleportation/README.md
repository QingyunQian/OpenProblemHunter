# Universal fault-tolerant gates that preserve amplitude-damping error structure

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1736](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1736) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

For equal-rate damping I give a continuous number-preserving implementation, scalar no-jump evolution, and a recursive universal Clifford and T construction using multiplexed resources. Explicit schedules give a positive threshold and a cubic failure bound versus a quadratic bound for a specified generic single-error policy.

Requires ideal loss flags, instantaneous boundary measurements with specified detector loss, free classical control and routing. The comparison is of certified budgets on matched hardware, not of optimal thresholds.

## Sources and relation to previous results

No earlier solution found on this card. Erasure conversion, CSS measurements and teleportation are established. I combine these with a timed recursive three-copy schedule, local Clifford frame closure and a conservative matched comparison.

[Fault tolerance review](https://arxiv.org/abs/2210.15844), [amplitude-damping Bacon–Shor](https://arxiv.org/abs/2503.22108), [dual rail](https://arxiv.org/abs/2212.12077), [bias-preserving gates](https://arxiv.org/abs/2607.00786). Uses standard Steane CSS encoding and gate teleportation.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A rail-preserving Steane teleportation circuit with a cubic flagged-failure recursion. A specified channel-adapted universal circuit construction with continuous fault support, no-jump analysis, positive threshold and resource comparison. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
