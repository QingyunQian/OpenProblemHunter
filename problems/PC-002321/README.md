# PC-2321 · Momentum-bright tangent modes and a shell-sensitive flutter test in the 2D Fermi polaron

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2321) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

At equal masses the low spectrum softens with momentum on the five-particle shell. A persistent quench line near 0.654 agrees with a bright branch near 0.651. A larger shell shifts the dominant signal between two branches.

All positive finite-box tangent modes, signed observable weights and a nonlinear bare-sea quench for multiple momenta and couplings.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 verify.py` with NumPy and SciPy. [Spectra and quench results](trace/check.txt).

Partial result. Two shells, local variational minimum and time window 96 in inverse Fermi energy. No claim for an infinite-bath decay time.

## Sources

[Qu, Dolgirev, Demler and Shi](https://arxiv.org/abs/2209.10998), [published version](https://doi.org/10.1103/6syc-njc5).
