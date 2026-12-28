# The para-hydrogen graviton line and a photon-counting obstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-2439](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2439) · full solution

The S(0) rotational line has a spontaneous graviton rate of about 4.15 × 10⁻⁴⁶ s⁻¹ in the calibrated rigid-rotor approximation. Even this dipole-forbidden line loses at most 1.42 × 10⁻³⁵ of its photon flux at fixed pump. A specified one-solar-mass dilute component gives about 4.0 × 10⁻¹¹ W of gravitational emission.

I derive the rotor matrix element and two-photon rate, separate para and ortho cascades, estimate magnetic-gradient leakage and solve the collisional population balance. An optimistic shot-noise comparison excludes this route to observation.

A negative observability result for the specified transition and source. The sensitivity ceiling uses only the E2 rate and is insensitive to uncertainty in the suppressed channels.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
