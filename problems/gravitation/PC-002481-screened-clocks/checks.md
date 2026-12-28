# Reproduction record for PC-2481

These are independent consistency checks of the calculations. The mathematical argument is in proof.md.

Program [verify.py](verify.py), single process, exit status 0. This is an expert-reviewed problem with no official checking program.

```text
R/a, bare surface field, aR/a0 1.888697509544391e-05 6.0507113807825565e-06 0.3548691185526348
state 1 <1/x>, <x> 1.0 1.5
state 2 <1/x>, <x> 0.25 6.0
ambient, core maximum (r<=R/2), screening fraction 1e-08 7.522802832147723e-24 0.001652698231774967
m_inf a0, field deficit fraction at a0 1.199958206026171e-09 1.8886975072780756e-05
eta, optical bound, hyperfine mixed, total hf 4.106776180698152e-30 1.1702520445621285e-29 3.338528570362631e-28 3.4206640939765943e-28
ambient, core maximum (r<=R/2), screening fraction 2e-08 7.522802832147723e-24 0.003305396463549934
m_inf a0, field deficit fraction at a0 4.242492923107749e-10 1.8886975087431275e-05
eta, optical bound, hyperfine mixed, total hf 8.213552361396305e-30 2.340504089124257e-29 6.677057140725262e-28 6.841328187953189e-28
differential fractional bound 1.061306789529842e-27
```

A transition-specific upper bound at leading order in the scalar perturbation and hyperfine interaction. The fixed-radius Pauli model, probe electron and other approximations are explicit.
