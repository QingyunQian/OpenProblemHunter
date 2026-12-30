# PC-12321 · Public research record

Partial record of the research and tests, with UTC timestamps. Private infrastructure and internal deliberations are excluded. See [references](README.md) and [results](check.txt).

- 2026-12-29 17:37–17:42. Opened the official statement, searched the paper title and data repositories, identified the 405 nm PCFS experiment and found the [Zenodo deposit](https://zenodo.org/records/18771837). Checked Eqs. 6–7 and the lag binning.
- 17:43:18. Downloaded the source tables to a remote CPU host and matched the deposit checksums. The three contrast ordinates at each optical delay are reported with individual errors.
- 17:48:45–17:48:47. Profiled a free common response per optical setting. The 1 mW, three-lag Gaussian fit had a residual score 310.42 on 52 nominal degrees of freedom, while a free affine interpolation scored 18.60 on 26. This prompted separate early and long-delay tests.
- 17:53:41–17:53:43. The two early Gaussian curves gave a score of 15.94. The middle/long pair scored 247.89. Computed interval constraints including a .01 calibration floor.
- 17:54:56. Loaded the archived visibility time series to set the rate scale. Checked the readout model against the supplement.
- 17:58:58–17:58:59. The finite-bin Poisson inequality and separate weight check both failed for one rate. Simulated the harmonic statistic under equal first contrast. The archived-rate forecast was long for a narrow window.
- 18:00:10–18:00:11. Added the broader uniform bin and reran from the normalized source tables. The two forecasts remain separated. [Output](check.txt).

- 18:36–18:41 UTC. Cross-review suggested an alternate optical delay and a test allowing arbitrary positive mixing of centered Gaussian increments. Integrated both checks into the public verifier and repeated the 1 mW raw-table calculation on the remote CPU. Added the phase-weight assumptions and the .02 systematic floor results to the analysis.

## Revision · 2026-12-30

The earlier exclusion interpretation is withdrawn. Applied the reviewer’s Toeplitz witness to the 0.68 s column and solved for the minimum additional floor for that witness. Searched both early columns numerically, then rounded both parameter sets and verified them across finite bins with a deterministic integration allowance. Repeated the simulation and table checks on a remote CPU.
