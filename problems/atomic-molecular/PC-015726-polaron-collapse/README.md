# Thermodynamic collapse and sharp statistics-dependent corrections in the Gaussian polaron model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-15726](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15726) · partial result

With the original Gaussian pair potentials and zero direct impurity interaction, the equilibrium energy falls quadratically in volume at every positive pair of densities and any nonzero attractive depth. For impurity–bath range no greater than bath–bath range I obtain the leading coefficient and matching orders for the excess energy, N^(11/6) for spin-polarized fermions and N^(3/2) for bosons.

The unrestricted finite-density extension has no extensive equilibrium polaron–cluster line. I also give a necessary and sufficient stability threshold for Gaussian impurity repulsion at equal ranges. A tagged-particle spectral count gives the Fermi lower bound even for correlated many-body states.

This answers the equilibrium question in a specified microscopic model. It does not decide the phase diagram of a gas with a stabilizing core or a metastability constraint.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Python 3.9 or later, standard library. The checks cover both loading regimes, the kernel inequalities and an explicit trial-energy sequence.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.
