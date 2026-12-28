# A finite-network theorem for the saturation of dipole stiffness reliability in two and three dimensions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-3488](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3488) · partial result

In a disordered axial network with unequal tensile and compressive stiffening I prove a zero large-force exponent of reliability on every fixed mesh. Both stiffness moments scale as F^(2/3) when expressed as mean and standard deviation. Simulations of two sizes in each dimension show an initial gain followed by saturation.

The argument controls the tangent stiffness through primal and dual work bounds, including edges with zero leading extension. Four disordered dipole tests check the crossover.

This is a fixed-network constitutive result. Geometric buckling and the infinite-system-first limit remain open.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Use Python 3.12 with NumPy 2.x and SciPy, with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
