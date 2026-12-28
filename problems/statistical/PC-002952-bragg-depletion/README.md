# An exponential bound against nearly saturated FCC Bragg peaks in the unrestricted ensemble

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-2952](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2952) · partial result

On the stated interval 0.746 < R² ≤ 0.75 I obtain a uniform small tolerance such that simultaneous near saturation of three primitive FCC amplitudes has a negative normalized log probability, bounded above by −1/200000 at speed N log(1/T) in the thermodynamic-first limit.

A diffraction and energy argument recovers occupancy with a small density of defects. A stable projected-volume estimate and an explicit entropy competitor apply without a displacement constraint or a one-particle-per-cell hypothesis.

The event is near saturation. This leaves weaker crystalline order and the full phase diagram open.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.
