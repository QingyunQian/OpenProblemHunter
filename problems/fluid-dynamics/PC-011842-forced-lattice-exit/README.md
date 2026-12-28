# No perpetual resolved vortex lattice under Gaussian shell forcing, even at energy balance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-11842](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11842) · full solution

For the fixed drag-free box with Gaussian white shell forcing and positive viscosity, continued survival of a resolved lattice has an exponentially decaying upper bound. Mean lifetime is finite even at zero mean energy drift. No invariant probability can be supported entirely on intact lattices.

The survival question of Sec. V, for every positive absolute visibility threshold or positive large-scale contrast, with translations allowed. I give the theorem for the continuous-time spectral dynamics and explicit energy hypotheses for a continuum version.

This concerns uninterrupted survival. It permits stationary statistics with recurrent formation. A zero-contrast topological convention is outside the theorem. The bound may be extremely weak numerically.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
