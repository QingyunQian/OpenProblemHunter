# A two-edge obstruction to equilibrium at the instant of random constraint insertion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-14861](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14861) · partial result

For every k ≥ 4 and every positive single-minority weight, one of two local tests at the last inserted edge detects a nonzero equilibrium error. The isolated-edge matching weight 1+1/k fails strictly on two edges even in the large-system limit.

Part (i), random sequential Metropolis with an exogenous edge list and immediate insertion at first feasibility. This concerns equilibrium with the last edge marked, assuming high-probability success.

An unmarked bulk bias, divergence of the algorithmic time and the threshold identification in (ii) remain open.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
