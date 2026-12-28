# A geometry-weighted shift inverse tested on near-critical Brill–Lindquist horizons

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-5101](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5101) · full solution

A positive preconditioner combines the inverse square root of the round shifted operator on either side of a geometric multiplier. I solved for the common apparent horizons of equal-mass binaries at separations 1.40 and 1.52 and recovered all three lowest modes to a normalized residual below 2e-7. At separation 1.52 and L=46 (2024 unknowns) the correction reduced mean inner iterations from 44.14 to 28.26. The weighted setup and solve took 4.72 s versus 11.61 s for full assembly, factorization and solve in the recorded run.

Construction, matrix-free implementation, distorted-horizon recovery and comparison to the specified N applications of each action. Checks include an independent generalized diagonalization and a subspace overlap test for the doublet.

Time-symmetric binary initial data near the common-horizon threshold. No general speedup is claimed. Shared geometry preparation is itemized separately. At L=20 and separation 1.52 dense assembly wins. Each timing is a single observation on the same shared CPU with one BLAS thread.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Use Python 3 with NumPy and SciPy. Set OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS to 1 before launch. Wall-clock observations vary.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
