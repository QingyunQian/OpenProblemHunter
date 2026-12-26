# PC-15428 · Equalizing correlation-hole depths leaves distinct spin-chain crossing scales

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15428) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Replacing relative depth by 0.1 with the transient above each minimum held fixed gives crossings around 9.9 and 54.8 for return and spin autocorrelation at length 12. The signed connected depth is negative.

A conditional scaling criterion and a four-observable exact diagonalization comparison through length 12 with phase-pairing plateaux.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 verify.py` with NumPy. [Tables and uncertainty](trace/check.txt).

Partial finite-size result. The small systems do not establish the reported asymptotic scalings or isolate all spectral contributions to a dip.

## Sources

[Equilibration study](https://doi.org/10.1103/PhysRevB.104.085117), [observability](https://arxiv.org/abs/2401.01401), [subsystem returns](https://arxiv.org/abs/2505.05572).
