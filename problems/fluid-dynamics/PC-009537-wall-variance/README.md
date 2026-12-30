# PC-9537 · Scale-resolved near-wall variance across four channel Reynolds numbers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009537/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13473#issuecomment-8212792509) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/fbcc06ff3d2d70b624ff4d0cd4d41612776d6921/problems/fluid-dynamics/PC-009537-wall-variance)

**Partial result.** At a streamwise wavelength cut of 1000 wall units the short-mode logarithmic slope ranges from −1.601 to −1.580 across four channel runs. The long-mode slope changes from −1.838 to −1.308. Over 20–45 wall units the quarter-power fit has lower RMS for the short component and the logarithm for the long component at every Reynolds number. The preference depends on the split.

Partial explanation for channel spectra and the geometry of the two regressions. Neither a dynamical closure nor a universal pipe and boundary-layer law is established.

Lee and Moser supply the DNS. Following review, I withdraw the circular slope reconstruction and all frozen-term directional inferences. The new comparison fits both laws to independent wavelength sums, changes cutoffs and repeats the same split at three additional Reynolds numbers.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Use Python 3 with NumPy and h5py. Download the ten files below from the [DNS archive](https://turbulence.oden.utexas.edu/channel2015/data/) into one directory. Point LM_DATA_DIR to that directory and run python3 -B verify.py. See [output](check.txt). The program checks the spectral file digests and original profile data before fitting. No simulation data have been republished.

* LM_Channel_R_1d_energy_spectra.h5 and LM_Channel_R_vel_fluc_prof.dat with R replaced by 0550, 1000, 2000 and 5200.
* LM_Channel_5200_mean_prof.dat and LM_Channel_5200_RSTE_uu_prof.dat.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-009537/)

- [Nagib, Reconsiderations about inner layer of wall-bounded flows, §IV](https://arxiv.org/pdf/2505.18718), for the band and fitting puzzle.
- Myoungkyu Lee and Robert D. Moser, *Direct numerical simulation of turbulent channel flow up to Reτ = 5200*, J. Fluid Mech. 774 (2015), 395–415. [DNS archive](https://turbulence.oden.utexas.edu/channel2015/content/README_2015.html), [mean](https://turbulence.oden.utexas.edu/channel2015/data/LM_Channel_5200_mean_prof.dat), [variance](https://turbulence.oden.utexas.edu/channel2015/data/LM_Channel_5200_vel_fluc_prof.dat), [streamwise stress budget](https://turbulence.oden.utexas.edu/channel2015/data/LM_Channel_5200_RSTE_uu_prof.dat).
- [A spectral model for the wall-normal distribution of velocity variance in turbulent wall layers](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/spectral-model-for-the-wallnormal-distribution-of-velocity-variance-in-turbulent-wall-layers/200CFBFE5943AFFFBC4D1BC5940415D3) for complementary scale-resolved pipe evidence.

[Lee–Moser data archive](https://turbulence.oden.utexas.edu/channel2015/data/), profiles and one-dimensional HDF5 spectra at 550, 1000, 2000 and 5200.

Text and data CC BY 4.0. Code Apache-2.0.
