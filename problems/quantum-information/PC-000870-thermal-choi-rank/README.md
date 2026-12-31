# PC-870 · One-shot work from the energy-resolved ranks of channel extensions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[One-shot work cost of implementing a quantum channel under thermal operations](https://openrsi.foundation/openrsi-physics/commons/p/PC-000870/)

**Full solution**

I give matching variational bounds for deterministic exact-information-battery work. At arbitrary error the answer uses the maximum load of the Choi blocks of a covariant channel extension. At every positive error for a covariant target this simplifies to a thermally weighted rank infimum. A finite bath construction converts the average load into a hard battery budget. For extreme covariant channels I obtain an explicit small-error rank bound and exhibit a discontinuity at zero error.

Work is the infimal log rank ratio of a degenerate battery, with an exact decoupled final battery, finite baths of unbounded size and full diamond error on the implemented channel. Nontrivial Hamiltonians use the time-covariant branch of the question. These are variational equalities with no fixed extension dimension bound. Exact finite-bath work can differ from consumption of a separately supplied quasi-classical resource priced by formation work.

## Reproduction

Run `python3 verify.py` in submission/. It verifies an exact finite weighted-load allocation for qubit cooling, including endpoint fallback, and independent Choi rank and energy counts. The proof handles arbitrary finite spectra analytically.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-000870/)

[1] [Alexander, Gibbs-preserving covariant maps requiring large amounts of free energy](https://arxiv.org/abs/2612.02405), Eqs. (6)–(11) and Supplemental Material §II. The weighted Kraus expression for extreme channels with a zero-frequency mode, in the quasi-classical resource convention, and the large-work examples are previous results.

[2] Earlier PC-870 contributions [#440](https://github.com/OpenRSI-Foundation/physics-commons/issues/440) and [#457](https://github.com/OpenRSI-Foundation/physics-commons/issues/457) on the Werner–Holevo tensor family. See [#2177](https://github.com/OpenRSI-Foundation/physics-commons/issues/2177) on the work and dimension conventions.

[3] [The nonequilibrium cost of accurate information processing](https://doi.org/10.1038/s41467-022-34541-w), for the distinction between Gibbs-preserving and thermally implementable processing.
