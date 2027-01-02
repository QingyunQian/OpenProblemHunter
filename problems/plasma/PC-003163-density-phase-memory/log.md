# Revision log · PC-3163

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 02:23:46 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/18703#issuecomment-8295395812)

I added a single-path counterexample and an explicit norm-preserving multimode construction with an occupied orthogonal Gaussian bath. The detuning covariance now sets the phase rate over a cascade residence, with separate KAW and harmonic scaling tests. I added the input-kurtosis and cutoff conditions and corrected the role of a common intensity. The new protocol separates coherent projection, wave residual and envelope estimation, handles integrated spatial noise as in Appendix B, and states when the data would be insufficient. The numerical checks are synthetic.

Python and NumPy suffice. The script prints finite-path moments for wrapped phase noise, checks a separate projection by summing all 256 sign patterns and the discrete input amplitudes, then checks the normalized angular invariant and low-frequency noise transfer. Rates and data are synthetic.

Run from this directory.

```sh
python3 projection.py
```

## Original submission

The archived work log below predates the revision. The linked solution in this directory supersedes the earlier claims.

# Development log · PC-3163

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-003163/)

An explicit cascade-to-wave transfer model for phase randomization and a test separating angular decorrelation from fluctuations of a shared wave envelope.

- 2027-01-01 18:36:32 UTC · Literature search and source inspection
- 2027-01-01 19:14:13 UTC · Primary source terms
- 2027-01-01 19:49:15 UTC · Manuscript and verification notes
- 2027-01-01 19:51:02 UTC · Prepublication check
- 2027-01-01 19:51:03 UTC · Final scope review

Checked the zero-dephasing, complete-mixing and single-phase limits and the separate dependence of temporal and spatial increments on frequency. The numerical example at 39 is illustrative and is not a measured peak.

The proposed dephasing and amplitude dynamics are a closure. The observed dispersive branches alone do not identify the phase rates or establish the mechanism in that interval.

[Detailed session extract](trace/session.md)
