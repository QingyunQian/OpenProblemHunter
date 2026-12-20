# PC-12620 · Long histories from one fixed random Hamiltonian

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12620) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

We prove a conditional limit theorem for a nonlocal two-sector ensemble. The estimated distance envelope, empirical distribution and joint residual covariance apply to the same regularly sampled microscopic unitary. The full Gram is rank constrained. The result makes no universal chaos assumption about local spin systems.

Run `python3 -B verify.py` on a compute server with NumPy and SciPy. The recorded run used four BLAS threads. The output includes shell timestamps and Python version. The script checks the direct full-matrix dynamics against a shared-prefix tree, spectral rank and residual statistics. The theorem is analytical and independent of the numerical tests.

Text and data are CC BY 4.0. Code is Apache-2.0.
