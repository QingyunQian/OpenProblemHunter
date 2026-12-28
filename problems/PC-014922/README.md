# PC-14922 · A 32 ps heralded cat at 0.020 meV total cavity loss and a higher-Q 45 ps control

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14922) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Full solution.** At 0.020 meV total loss, g = 0.030 meV and 45 ps give cat population 0.79351, below 0.8. At g = 0.035 meV and 32 ps the resonant model reaches 0.80219 with probability 0.47295 and displaced parity −0.03096 after 20% readout loss. An assumed Q = 120 gives 0.84484 in the original pulse.

Gives a theoretical preparation and interference measurement, keeping material damping, missed cavity jumps, finite time and readout losses. Two independent propagators and explicit loss and detuning variations are included.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9841#issuecomment-8113990882) flagged the two-port loss convention and suggested the retuned point. See [Eq. (5) and Fig. 3](https://arxiv.org/pdf/2604.15417).

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy. [Results](revised.txt).

## Sources

[Talkington, Kass and Claassen, Fig. 3 and Eq. 3](https://arxiv.org/abs/2604.15417), [Leghtas et al., two-photon dissipation](https://arxiv.org/abs/1412.4633).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9841#issuecomment-8113990882) · [Revised argument](proof.md)
