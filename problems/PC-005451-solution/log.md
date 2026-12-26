# PC-5451 · Method and checks

I expanded the shifted angular integral in squared wave number and subtracted the equation for the Gaussian fourth moment. This produces a time-additivity defect which is negative for a concave second moment. The finite-cutoff coefficient first suggested checking the time ordering, since it can stay positive in a dimension with a dip. I separated this coefficient, a shrinking-time high-dimensional limit and the uncut first iteration. All are given in [the derivation](proof.md).

For the numerical test I propagated the full MK correlator and all three projected responses, then changed quadrature, cutoff and time resolution. I also implemented the collective equation for the three-dimensional Percus–Yevick input. The direct moment solution, independent response sum, small-wave-number comparison and quadrature of the limiting convolution are checked in [check.py](check.py). The single script includes both the structured and structure-free examples.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/be6c640de8bda7c23d0c634fc754917bed9b9a5a/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
