# PC-5451 · Method and checks

I expanded the shifted angular integral in squared wave number and subtracted the equation for the Gaussian fourth moment. This produces a time-additivity defect which is negative for a concave second moment. The finite-cutoff coefficient first suggested checking the time ordering, since it can stay positive in a dimension with a dip. I separated this coefficient, a shrinking-time high-dimensional limit and the uncut first iteration. All are given in [the derivation](proof.md).

For the numerical test I propagated the full MK correlator and all three projected responses, then changed quadrature, cutoff and time resolution. I also implemented the collective equation for the three-dimensional Percus–Yevick input. The direct moment solution, independent response sum, small-wave-number comparison and quadrature of the limiting convolution are checked in [check.py](check.py). The single script includes both the structured and structure-free examples.

A cross-check after submission revealed a missing factor of squared wave number in the last control. I withdrew the original HS rows on [the same issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/9267) and repeated the calculation using the normalization in Sec. 4. This revision supersedes the auxiliary HS results of [the initial version](https://github.com/QingyunQian/OpenProblemHunter/tree/82442973c5ed1b50de71cd535eda26c6eb200d8b/problems/PC-005451-solution). Earlier draft and output records in the trace document the correction history.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/05d43a36ad573bf21a18490c3fba42e02dedfc06/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9267#issuecomment-8107585363). Partial result on early-time response and sampled MK minima. A quantitative near-arrest explanation across dimensions and higher-dimensional structured hard-sphere tests remain open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
