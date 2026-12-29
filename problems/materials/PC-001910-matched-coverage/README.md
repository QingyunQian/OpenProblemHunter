# PC-1910 · Matched formula tests of crystal error at low site coverage

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001910/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The test uses JARVIS-DFT and a one-layer graph network with a trained readout. Within matched formulas, two high-poor-coverage structures meet the 100 meV/atom tolerance at each training size, but none do on the five formulas straddling the split at both sizes. Evidence for a general advantage or penalty is limited by the overlap.

Run `python3 -B verify.py` using Python 3.10+ with NumPy and SciPy, preferably one BLAS thread. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Li et al.](https://arxiv.org/abs/2406.06489) discuss representation overlap in out-of-distribution benchmarks.
* [Challenge 4734](https://github.com/OpenRSI-Foundation/physics-commons/issues/4734) concerns site-level identifiability. Its status and title were checked in the issue index.
* [NIST JARVIS](https://www.nist.gov/publications/joint-automated-repository-various-integrated-simulations-jarvis-data-driven-materials), [retrieval module](https://jarvis-tools.readthedocs.io/en/develop/_modules/jarvis/db/figshare.html) and [data archive](https://ndownloader.figshare.com/files/38521619). External data are accessed in memory or via the read-only cache described in the solution.

Text and data CC BY 4.0. Code Apache-2.0.
