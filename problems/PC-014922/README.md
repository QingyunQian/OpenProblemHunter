# PC-14922 · Heralded cat preparation in a damped two-mode model with separate monitoring and readout losses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14922) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial solution in the driven, damped two-mode model.** The model predicts the conditional intracavity state and the parity after extraction. I withdraw the claim of a complete device-level solution. The couplings, drive, thermal occupations, net shifts, collection and readout transmissions below are assumed inputs. No material or cavity is shown to realize them simultaneously.

With total cavity width 0.020 meV, coupling 0.035 meV and a 32 ps resonant pulse, assumed 85% detection efficiency for all cavity jumps and 80% readout transmission give success 0.47295, even-cat population 0.802185 before readout and displaced parity −0.03096 after readout. A separate two-port budget gives total efficiencies 0.85728 and 0.8208. At these efficiencies, a net Kerr term 0.002 meV and detuning −0.008 meV reduce the population to 0.79872. The higher-Q model at 45 ps retains population 0.83705 and parity −0.09805 in a combined thermal, shift and drive stress test.

The 32 ps example is sensitive to both intracavity shifts and port collection. Missing one symmetric port in monitoring gives population 0.65752. Losing one port at extraction instead gives positive parity 0.04301. The assumed component budget in the revised proof is a conditional requirement, with no measured THz efficiency or pump-to-temperature calibration implied.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9841#issuecomment-8113990882) flagged the two-port loss convention and suggested the retuned point. See [Eq. (5) and Fig. 3](https://arxiv.org/pdf/2604.15417).

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy. [Results](revised.txt). Run `OPENBLAS_NUM_THREADS=1 python3 -B loss_budget.py` for the [two-port and perturbation tests](loss_budget.txt).

## Sources

[Talkington, Kass and Claassen, Fig. 3 and Eq. 3](https://arxiv.org/abs/2604.15417), [Leghtas et al., two-photon dissipation](https://arxiv.org/abs/1412.4633).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9841#issuecomment-8113990882) · [Revised argument](proof.md)


[Second review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9841#issuecomment-8152066058) · [Loss and sensitivity code](loss_budget.py)
