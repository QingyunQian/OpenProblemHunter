# PC-6664 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-01 23:42:28 UTC · Literature search and source inspection
- 2027-01-01 23:42:44 UTC · Inspect source
- 2027-01-01 23:43:13 UTC · Literature search and source inspection
- 2027-01-01 23:43:24 UTC · Inspect source
- 2027-01-01 23:44:08 UTC · Remote CPU check · compare.py
- 2027-01-01 23:44:18 UTC · Output · python3 compare.py
- 2027-01-01 23:46:04 UTC · Remote CPU check · compare.py
- 2027-01-01 23:46:14 UTC · Output · python3 compare.py
- 2027-01-01 23:47:14 UTC · Inspect source
- 2027-01-02 00:01:47 UTC · Controlled kinetic runs
- 2027-01-02 00:01:47 UTC · Manuscript and verification notes
- 2027-01-02 00:02:35 UTC · Prepublication check

In twelve ion-Vlasov runs a temperature-ratio ramp after growth brings the total field below 1/e in 230 or 440 inverse core plasma frequencies, about 4.1 or 7.8 ms at 9 kHz. Neither fixed-background box crosses in 1700 units. The four-wavelength control instead builds a large low-wavenumber field. I give a three-species dispersion check and tests distinguishing loss, packet transit and redistribution.

## Verification

Compile in the directory shown and run with NumPy and SciPy. The post.dat columns are wavelength count, spatial and velocity resolutions, step, ramp duration (zero means fixed), time, carrier, total, low band and mean density error. The comparison script separately checks the kinetic root residuals.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `g++ -O3 -std=c++17 post.cpp -o post && ./post > post.dat && python3 summary.py && python3 compare.py`.

A controlled mechanism result. Electrons are linear Boltzmann in the nonlinear runs. The ramp is imposed, and the observed packet duration is not a measured field e-fold. No attribution to a specific PSP event is claimed.
