# Sharp information orders for both sampling geometries and the first scattered Fourier thresholds

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-3496](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3496) · partial result

With D the on-site variance, D ∼ (log L)/(2π), the information is of order 1+K/√D in a square and K√((1+log(L/√K))/D) in scattered design expectation. No Fourier component is half resolved on a subextensive square. For scattered sites at K ∼ c log L, the limiting posterior/prior ratio for mode p is (1+4c/(1+4π²|p|²))⁻¹. I also obtain a uniform no-Zipf regime.

I address the actual logistic binary channel. The information bounds use a dyadic mixed-block code and conditional field innovations. The mode calculation uses a finite-frequency Gaussian comparison with a Bayes-risk limit. I keep the random constant mode specified by the covariance.

The sharp large-sample growth of the resolved-mode count, equality thresholds and rank tails outside the proved regimes remain open. Scattered designs are revealed.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Use Python 3.12 with NumPy 2.x and SciPy, with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
