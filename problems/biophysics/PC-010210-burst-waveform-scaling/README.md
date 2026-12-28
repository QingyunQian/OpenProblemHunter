# A fanout-order obstruction to waveform collapse at fixed degree histogram and duration law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-10210](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10210) · partial result

Two bidirectionally connected spiking circuits with the same degree histogram, edge weight histogram, cutoff and exact burst duration law give different answers to amplitude-rescaled collapse. The second circuit has two subsequential profiles separated by 1/2 on a macroscopic interval. A modified construction makes the relative size modulation quadratically small in the waveform perturbation.

A structural counterexample and an if-and-only-if fanout criterion for the heterogeneous-coupling class. I use the power-law rescaling test and compare direct graph propagation with an exact conditional calculation.

The size distribution has a power-law envelope. Refractoriness suppresses within-burst echoes. The matched four-model empirical comparison and time-warping test are open.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
