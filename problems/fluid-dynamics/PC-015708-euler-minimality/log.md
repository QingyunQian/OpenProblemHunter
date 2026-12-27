# Work log for PC-15708

Fix momentum before using the energy-enstrophy inequality. This gives a saturated class. To test whether a steady state is always minimal, use high-frequency zonal data and two disjoint nonzonal perturbations with opposite energy shifts. A doubly stochastic kernel puts the generating Laplacian in the closure, while conditional expectation does so for the projected field.

Run `python3 verify.py`. Exact checks cover the folded latitudes, four extrema, scaled Laplacian and a derivative margin. The projection perturbation and intermediate-value step are analytic.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
