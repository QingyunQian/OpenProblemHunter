# PC-6814 · An exact aperture spectrum and an optimal scan design for random-phase electron probes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Dose efficiency of random phase illumination and ptychography under finite programmable phase-plate fill factor](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6814)

**Full solution**. Calibrated coherent masks in an image-conjugate plane, overlapping translated scans, full diffraction detection. Per-delivered and per-upstream information, nonpiston phase precision and normalized Zernike comparison.

The Fisher spectrum separates a random-walk factor depending only on open pixel count from the aperture autocorrelation. Balanced pair coverage minimizes mean local variance. At half fill on a 4 by 4 field, two adjacent rows require about 0.212 times the specimen dose and 0.424 times the upstream dose of normalized 2D Zernike contrast [Eq. (2) at C = 1/2](https://arxiv.org/pdf/2408.10590#page=4). The ideal periodic model shifts just the discrete DC mode, giving a tenfold smaller reference variance than the paper's finite phase plate. Against that ideal reference the corresponding ratios are 2.119 and 4.237. The ordering therefore reverses. A checkerboard at the same fill has an exact extra null mode.

Ideal projection of the calibrated pattern onto the specimen, known independent phases, complete detection and no incoherent background. Results are Fisher limits per randomized exposure, not a low-count reconstruction guarantee or an estimate of the actual coherence of a specific device.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
