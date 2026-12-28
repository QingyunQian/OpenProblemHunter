# Extensive soft directions above one half and an open gradient basin near the slider endpoint

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-6105](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6105) · partial result

At fixed square exclusion ratio ρ between √(2/π) and 1, every stacked row family studied here has at least (2(1−ρ)²+o(1))N additional Hessian zero directions beyond sliding and translation. For a different sequence R=m−1/2 the normal Hessian is generically positive and an open set of uniform initial configurations flows to noncrystalline sliders.

An exact Fourier-sector rank argument separates the constraint-count threshold from transverse harmonic stability. A normal contraction argument turns the endpoint rank calculation into positive quench probability for every m≥16.

This does not establish a probability uniform in size or the proposed thermodynamic discontinuity.

## Reproduce

Run `python3 -I verify.py` from this directory with assertions enabled. Use a recent Python 3 interpreter. The checks exercise intermediate calculations. The argument and assumptions are in the proof.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. GPT-6.3 Astra assisted with the derivation and checks. The materials include the Python verification program.
