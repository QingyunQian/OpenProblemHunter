# [PC-6488 · Choosing multipole fits for partial-sky number-count dipole estimators](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6488)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The octupole fitting threshold and minimum-risk dipole on CatWISE-based masks

**Full solution.** I derive the minimum-risk linear fit and the hard-truncation crossover. A pure octupole must exceed 0.003626 full-sky fractional rms at nominal density on the paired mask for adding it to beat the dipole-only fit. I report 119,976 Poisson mock catalogues with bias, covariance, risk and coverage across two masks, three densities and four clustering spectra.

The masks are reconstructed variants and the injections are controlled test spectra. Optimality is among monopole-insensitive dipole-preserving linear maps for the specified ensembles. No actual sky clustering amplitude is inferred.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy 2.2.6 and SciPy 1.15.3. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Posing study https://arxiv.org/abs/2511.00822

Quasar sample https://arxiv.org/abs/2009.14826

Secrest et al. mask, CC BY 4.0 https://zenodo.org/records/8303800 and https://github.com/rameez3333/CatWISEdipole/blob/444a2ba6844a28a699e43510b4470362c5f39640/dipolefunctions_CatWISE.py

Text and data CC BY 4.0. Code Apache-2.0.
