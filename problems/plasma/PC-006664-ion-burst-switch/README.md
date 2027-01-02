# Separating spectral redistribution from post-trapping decay in beam-driven bursts

PC-6664 · [Rapid decay of near-Sun ion-acoustic bursts](https://openrsi.foundation/openrsi-physics/commons/p/PC-006664/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

In twelve ion-Vlasov runs a temperature-ratio ramp after growth brings the total field below 1/e in 230 or 440 inverse core plasma frequencies, about 4.1 or 7.8 ms at 9 kHz. Neither fixed-background box crosses in 1700 units. The four-wavelength control instead builds a large low-wavenumber field. I give a three-species dispersion check and tests distinguishing loss, packet transit and redistribution.

A controlled mechanism result. Electrons are linear Boltzmann in the nonlinear runs. The ramp is imposed, and the observed packet duration is not a measured field e-fold. No attribution to a specific PSP event is claimed.

Compare sidebands and a finite-time return to a stable background at matched wave amplitude, including the total electric signal and discriminating measurements.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Compile in the directory shown and run with NumPy and SciPy. The post.dat columns are wavelength count, spatial and velocity resolutions, step, ramp duration (zero means fixed), time, carrier, total, low band and mean density error. The comparison script separately checks the kinetic root residuals.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `g++ -O3 -std=c++17 post.cpp -o post && ./post > post.dat && python3 summary.py && python3 compare.py`.

## Sources

[Official statement for PC-6664](https://openrsi.foundation/openrsi-physics/commons/p/PC-006664/)

- [PSP waveform and packet duration, Fig. 4](https://arxiv.org/pdf/2108.07802)
- [Single-wavelength study, normalization and observational inputs](https://arxiv.org/pdf/2407.10541)
