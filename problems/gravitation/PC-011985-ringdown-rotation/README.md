# PC-11985 · Where the dominant turns reverse in two fitted ringdown responses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011985/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14229#issuecomment-8210518576) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/20ab83d344796341961db44c921d22f465fabfec/problems/gravitation/PC-011985-ringdown-rotation)

**Partial result.** An extremal polynomial test classifies the direction of the largest phase rate in the London fits. The 440 turn changes from +1.25 rad locally at zero spins to −3.18 rad at (−0.8,0.4). An 81 by 81 map includes reversal regions for both modes.

A description of the fitted responses in Eqs. (11) and (13) of London. The physical origin of the merger cancellation remains open.

London gave the complex calibration and noted local turns. Pacilio et al. discussed plotting wraps. This gives a branch-independent angular-velocity decomposition, a spin-dependent location and winding test and a separate catalog check. I add the full-domain direction criterion, an explicit spin grid and the opposite-sign control requested in review.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Use Python with NumPy. Run python3 -B orient.py for [the map](spins.csv) and save its stdout as orient.txt. Run python3 -B verify.py for [the original mode checks](check.txt). See catalog.py, sxs.dat and POSTMERGER-LICENSE.txt for the separate catalog comparison. The original third-party license remains in place.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-011985/)

- [London, Modeling ringdown II, Eqs. (6), (11), (13)](https://arxiv.org/pdf/1801.08208)
- [Pacilio et al., Flexible mapping of ringdown amplitudes](https://arxiv.org/pdf/2408.05276)
- [Black hole spectroscopy review](https://arxiv.org/abs/2505.23895)
- [Pinned postmerger SXS amplitudes and phases](https://raw.githubusercontent.com/cpacilio/postmerger/558426b0ee3ea13ae2966eeb741932bff85c6849/postmerger/data/NR_fits/3dq8_20M_SXS_fits.pkl)
- [Pinned waveform metadata](https://raw.githubusercontent.com/cpacilio/postmerger/558426b0ee3ea13ae2966eeb741932bff85c6849/postmerger/data/waveform_params/SXS_params.csv)
- [Postmerger data tutorial](https://raw.githubusercontent.com/cpacilio/postmerger/558426b0ee3ea13ae2966eeb741932bff85c6849/examples/data_for_3dq8_20M.ipynb)
- [Upstream MIT license](https://raw.githubusercontent.com/cpacilio/postmerger/558426b0ee3ea13ae2966eeb741932bff85c6849/LICENSE)
