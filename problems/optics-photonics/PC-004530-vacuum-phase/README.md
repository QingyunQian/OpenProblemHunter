# Unbounded unwrapped vacuum phase at arbitrarily small positive loss

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-4530](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4530) · full solution

For every fixed 0<β<1, b,L>0 and every positive loss budget, the supremum relative to αL/(4βb) is infinite. I construct a sequence of finite, axially confined annular structures with local passive causal transverse response. Loss is O(√δ) while the phase grows as a positive constant times δ^(−1/2).

A weighted adjoint Maxwell-field bound controls all multiple scattering and radiative loss uniformly as the number of transverse scales diverges. The exact zero-loss endpoint gives zero phase for finite structures and under the stated causal boundary-value interpretation for infinite slabs.

Only axial length is bounded by the question. Transverse size, static susceptibility and response time grow without bound in the sequence. The phase is unwrapped.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.
