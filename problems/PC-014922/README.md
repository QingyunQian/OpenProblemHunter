# PC-14922 · A 45 ps heralded Higgs-polariton cat protocol with a lossy negative fringe

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14922) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

In a resonant two-mode model on the NbSe₂ Fig. 3 scales, a material drive and no-click herald give an even cat of amplitude 1.5 with population 0.84484 at probability 0.51028. The displaced parity remains −0.09089 after 20% readout loss.

Gives a theoretical preparation and interference measurement, keeping material damping, missed cavity jumps, finite time and readout losses. Two independent propagators and explicit loss and detuning variations are included.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy. [Results](trace/check.txt).

Feasibility is conditional on the specified effective Hamiltonian, cold baths, calibrated drive and efficient monitoring. No experimental detection or measured pump threshold is claimed.

## Sources

[Talkington, Kass and Claassen, Fig. 3 and Eq. 3](https://arxiv.org/abs/2604.15417), [Leghtas et al., two-photon dissipation](https://arxiv.org/abs/1412.4633).
