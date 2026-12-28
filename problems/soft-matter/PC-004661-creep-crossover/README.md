# A moving shear band yields two noncommuting creep exponents at one steady flow law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-4661](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4661) · partial result

One steady exponent n=0.41 can coexist with a fluidization exponent 1.939 or 1.199 in a serial front model. The control parameter is Nδ^a, where a is the lower-tail exponent of deficits from the hardest local slice. An atom at the hardest stress changes the limiting exponent.

I calculated passage times through a localized front, included sample-threshold mixing in the ensemble rate, and checked the finite-size crossover against quadrature and discrete slices.

The model predicts an independent test of the local deficit law. Whether that law holds in the referenced glasses is open.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Use Python 3.12 with NumPy 2.x and SciPy, with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
