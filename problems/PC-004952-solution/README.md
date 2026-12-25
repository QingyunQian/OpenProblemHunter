# [PC-4952 · Relative amplitude of past-lightcone angular correlations versus homogeneous cosmic drift of varying constants](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4952)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## When sky fluctuations beat cosmic drift, including unique and repeated transitions

**Full solution.** I compute both shell amplitudes for a linear-potential and a massive spectator from z = 1 to 1100. At initial rms per log interval A twice the homogeneous excursion L, the quadrupole overtakes drift near z = 4.51 and 4.53 respectively. In pure radiation with the linear potential and the same ratio, I prove exactly one positive crossing for every multipole ℓ ≥ 2, strictly increasing normalized redshifts tending to 0.6471881908, and two dipole crossings. At A/L = 6 the ℓ = 5 mode instead crosses exactly three times. I give endpoint criteria for spectral tilt and finite cutoffs, compare directly at zero drift and prove that the switch count has no uniform bound if both multipole and amplitude ratio can vary with no spectral cutoff.

First-order thin shells for specified models. The analytic proofs and interval certificates are distinguished from numerical predictions for a mixed expansion history. The unbounded-count result allows increasingly high multipoles and redshifts. The comparison concerns amplitudes, independent of survey errors.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy 2.2, SciPy 1.15 and python-flint 0.9.0. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Posing review and survey https://arxiv.org/abs/1009.5514 and https://arxiv.org/abs/2410.07281

Spatial variation and observational context https://arxiv.org/abs/1310.2152 https://arxiv.org/abs/1306.1232 https://arxiv.org/abs/1808.07486

Bessel integrals and addition theorem https://dlmf.nist.gov/10.22.E57 and https://dlmf.nist.gov/10.60.E2

Text and data CC BY 4.0. Code Apache-2.0.
