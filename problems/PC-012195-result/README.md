# PC-12195 · Linear quantum phase-query lower bound for full rank versus half rank with polynomial conditioning

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Near-linear quantum query lower bound for real-matrix rank testing](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12195)

**Full solution**. All three questions for the real dyadic phase oracle, with no upper bound on its chosen precision.

For all sufficiently large $`n`$, even with $`\Delta_n=n^{-16}`$ the promised rank test needs more than $`\lfloor(\lfloor n/2\rfloor-(n\bmod 2))/2\rfloor/2`$ queries. The proof represents the response of a full-rank Gaussian product on all low-rank Fourier modes by a signed combination of half-rank responses with total variation below 1.02.

The inverse polynomial is sufficient and its exponent is not optimized. Signed weights enter a linear identity on bounded acceptance probabilities. They are never used as sampling probabilities. The off-promise tails are bounded explicitly.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
