# A boundary-survival law for tin filaments separates count dispersion from diameter dispersion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-6553](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6553) · full solution

Independent survival of boundaries between adjacent tin filaments yields nearly constant k but not constant β or log-step variance. The rescaled diameter has limiting tail exp(−x²), with log variance π²/24. At cycle 8 the predicted and observed kinetic tails at four times the bulk mean area were 0.015970 and 0.015987, versus 0.055878 for the matched lognormal.

I derived finite-length counts and the size distribution and tested them with individual boundary histories. A second model with shared anneal fluctuations distinguishes constant log-step noise from constant β.

The question asks for an explicit aggregation process. This is a one-dimensional adjacency model of columnar filaments tested against kinetics, without a fit to film micrographs.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Use Python 3.12 with NumPy 2.x and SciPy, with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
