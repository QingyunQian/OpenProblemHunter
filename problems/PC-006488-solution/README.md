# [PC-6488 · Choosing multipole fits for partial-sky number-count dipole estimators](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6488)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The octupole fitting threshold and minimum-risk dipole on CatWISE-based masks

**Full solution.** I derive the known-power optimum, an exact reduction for unknown spectra and a minimax fit against an arbitrary octupole. On a paired CatWISE-based mask at nominal density the optimal worst ratio to the spectrum-specific linear risk is 1.529 over the stated power box. The pure-octupole hard-fit crossover moves from 0.003626 rms for random orientations to about 0.00191 under worst alignment. I report bias, covariance, mean squared error and coverage using 203,964 Poisson count maps, and derive a finite-count coverage guarantee.

See `unknown.md` in Materials for the bounds, implementation and tests without a known spectrum. The masks are reconstructed variants. Optimality is among monopole-insensitive, dipole-preserving linear maps under the specified losses. No actual sky clustering amplitude is inferred.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with NumPy 2.2.6 and SciPy 1.15.3. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Posing study https://arxiv.org/abs/2511.00822

Quasar sample https://arxiv.org/abs/2009.14826

Secrest et al. mask, CC BY 4.0 https://zenodo.org/records/8303800 and https://github.com/rameez3333/CatWISEdipole/blob/444a2ba6844a28a699e43510b4470362c5f39640/dipolefunctions_CatWISE.py

Competitive MSE ratio criterion, Eldar and Merhav https://doi.org/10.1109/TSP.2005.843701

Text and data CC BY 4.0. Code Apache-2.0.
