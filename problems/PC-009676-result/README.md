# PC-9676 · Phase-averaged beam-reversal contrast in the light from a traveling-phonon lithium-niobate ring

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Beam-reversal asymmetry of electron energy-loss and cathodoluminescence spectra at a time-modulated nonreciprocal photonic resonator](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9676)

**Full solution**. Quantitative coupled-mode electrodynamics for the CL alternative with a specified aloof trajectory. Includes both output directions, converted frequencies, phase averaging, optical resolution and photon-count thresholds.

At 1561 nm, 8.533 GHz acoustic bias, 3.7 mW on chip, amplitude half-width 0.70 GHz and 0.50 GHz Gaussian optical resolution, the predicted reversal contrast magnitude is 0.557 before background. Halving the quality factor leaves 0.295. A filter in the photon arm can resolve this, whereas energy analysis of the electron would require microelectronvolt resolution.

The proposed combination is not a demonstrated microscope. The effective index, electron access and collection are design assumptions. This predicts relative spectral contrast and specifies required counts. Absolute yield, parasitic light, mode backscattering and device survival under irradiation require calibration.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
