# A screened-core bound for the hydrogen optical and hyperfine clock ratio

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-2481](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2481) · full solution

For the two specified ambient fields I obtain a differential fractional shift below 1.07 × 10⁻²⁷ in the stated nonrelativistic hydrogen model. I compare the 1S–2S spin centroid with the ground-state hyperfine interval after common redshift removal.

The calculation encloses the nonlinear finite-nucleus profile, proves screening and uses a radial reduced resolvent to bound the full contact–scalar cross term without summing a truncated spectrum. It includes the spatial kinetic perturbation and the magnetic mass factors.

A transition-specific upper bound at leading order in the scalar perturbation and hyperfine interaction. The fixed-radius Pauli model, probe electron and other approximations are explicit.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.


## Magnetic term after review

The revised proof includes the electron inverse-mass gradient and an exact positive-kernel identity. The previous numerical ceiling survives. The additional check evaluates five radial profiles.
