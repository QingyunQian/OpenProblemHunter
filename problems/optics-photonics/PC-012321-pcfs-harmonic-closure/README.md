# PC-12321 · Two PCFS laws with arbitrarily small contrast separation inside both early data boxes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012321/) · [Solution](proof.md) · [Check](verify.py) · [Research record](log.md)

The old pair forecast is withdrawn. The 32 μs column excludes both design points under my own tolerance. A common limiting curve fits all 54 early ordinates with slack exceeding 0.0018. Two distinct finite-rate path laws, continuous OU and Poisson redraw, then fit simultaneously with a common linewidth and variance, yet admit arbitrarily small separation away from zero lag. A uniform finite independent-pair budget cannot be inferred under these assumptions. The late-column PSD obstruction remains.

I reproduced the reviewer's 6 and 14 failures, removed the emitter-specific discrimination and exposure claims and added a common-parameter construction plus an adaptive finite-budget lower bound.

## Reproduction

Run `python3 -B verify.py` with NumPy. The code checks the source digests and both failed predictions, verifies early-bin fits and the strict common slack, and tests the PSD witness. See [output](check.txt) and [tables](raw/).

## Sources and scope

[Delteil, Buil and Hermier, PCFS of a B center](https://arxiv.org/abs/2511.11428), Eqs. 6–7, Figs. 5–9 and supplement. [Source data by the same authors](https://zenodo.org/records/18771837), version 1, CC BY 4.0, files for Figs. 5a–d, 6, 9b and S4a. The included tables retain the data and headers with normalized line endings.

The microscopic mechanism remains unresolved. The early fits are explicit feasibility witnesses. The Toeplitz test vector was supplied by the reviewer. The additional calculation gives a lower bound on the required calibration allowance. The work record is partial.

Text CC BY 4.0. Code Apache-2.0. The seven data files under raw are by Delteil, Buil and Hermier, CC BY 4.0 as linked above.
