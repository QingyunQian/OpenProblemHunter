# [PC-10979 · Quantum-reference-frame spacetime scaffold for a unitary causal-inequality-violating process](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10979)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Finite Alice and Bob port charts for a three-visit Lugano circuit

**Partial result.** I add two clock-and-position controlled realizations and an explicit finite unitary between Alice and Bob history ports to the known three-visit circuit of Wechs, Branciard and Oreshkov and its time-stamped presentation in Example 6 of Salzger and Vilasini. The circuit, its violation of acting once and the causal game are prior work. The two charts have common exterior ports and reproduce the same contracted unitary on the prescribed reference inputs, with coherent access to Charlie's dilation and inverse. I do not identify Charlie's logical time-delocalized subsystems in these charts or establish a perspective localizing his logical operation.

This is a partial result under the multi-visit relaxation. Charlie must keep his memory coherent across three interactions. The code tests the change of chart on clock and position registers and retains an offset qubit. The literal visits do not exhibit a single localized Charlie operation.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10+ and its standard library. Optional `legacy_check.py` uses NumPy and reproduces `legacy_output.txt` for the matter-only regression. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Frame construction and open question, especially Sections IV.3–V https://arxiv.org/abs/2604.02873

Fixed-spacetime obstruction and multi-visit description, Example 6 https://arxiv.org/abs/2605.08351

Wechs, Branciard and Oreshkov, time-delocalised implementation https://arxiv.org/abs/2201.11832

Text and data CC BY 4.0. Code Apache-2.0.
