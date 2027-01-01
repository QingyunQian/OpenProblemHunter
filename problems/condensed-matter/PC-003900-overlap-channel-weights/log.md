# Development log · PC-3900

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-003900/)

An exactly soluble model for the peak-bias distribution, a test using the two published radii, and predictions at larger radius and in other dimensions.

- 2027-01-01 19:16:56 UTC · Literature search and source inspection
- 2027-01-01 19:20:07 UTC · Primary source terms
- 2027-01-01 19:21:35 UTC · Remote CPU check · shape.py
- 2027-01-01 19:21:46 UTC · Execution output · python3 shape.py
- 2027-01-01 19:22:38 UTC · Manuscript and verification notes
- 2027-01-01 19:24:43 UTC · Prepublication check
- 2027-01-01 19:24:49 UTC · Final scope review

The executable inverts both reported skewnesses using polygamma functions, checks positivity of the two-component intensities and produces all shape, skewness and excess predictions. These inputs are published approximate central values.

This is a mechanistic model tested against reported summaries. The raw histograms, independence of channel weights and universality across liquids have not been established. The two-radius fit is descriptive.

[Detailed session extract](trace/session.md)
