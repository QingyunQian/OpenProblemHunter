# Frequency-resolved errors of inverse reconnection scaling and a minimax test with a harmonic tail bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-8641](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8641) · full solution

At fixed fundamental tension Gμ=1e-11 the 1/p template overshoots the F-only result by factors of about 15.15 to 7.50 on the sampled p=0.001 to 0.007 range. In an explicit three-species model at p=0.007 it instead undershoots at 1 nHz and overshoots at 100 nHz. Even the best constant rescaling leaves at least a factor 2.47 error there, or 2.20 with an added interspecies loss law. A power-sum bound controls all omitted harmonics on the time grid.

This answers the fixed-tension template-accuracy question within stated velocity-dependent one-scale models. Seven p values, five frequencies, the changing birth length, independent heavy species and encounter losses are compared to a common reference. There is no species-independent conversion from a template amplitude to p.

The leading small-p F-loop scaling and the relevance of heavy strings are established results. The contribution is the shape and accuracy test with controlled harmonic tails. The time and ODE integrations are numerical. Radiation scaling, the expansion history and the encounter law are assumptions. This is a model comparison without a PTA refit or calibration of microscopic junction rates.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Use NumPy 2.x and SciPy with OMP_NUM_THREADS, MKL_NUM_THREADS and OPENBLAS_NUM_THREADS set to one. The finite-cutoff test, infinite-tail estimate and time refinements are included.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
