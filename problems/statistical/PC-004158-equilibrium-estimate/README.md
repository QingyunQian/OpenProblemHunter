# Independent sampling of a stealthy canonical limit by three-block closure

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-4158](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4158) · partial result

At fixed density 3 and χ=1/5 in an anisotropic three-dimensional periodic family, I give a direct sampler with total variation error at most ε and expected O(N/ε) real operations per independent draw. There is no Markov-chain mixing time.

A longitudinal root constraint combines with a transverse random-walk bridge. Rotating three macroscopic blocks gives an inverse-area Jacobian. Density estimates bound the effect of clipping it. A remote run generated a configuration with 100,026 particles.

The controlled law is for the specified long-channel family. Bounded aspect ratios remain open. The TV guarantee concerns the ideal continuous algorithm, with a floating-point implementation supplied for checks.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.
