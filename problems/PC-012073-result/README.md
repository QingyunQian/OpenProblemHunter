# PC-12073 · A symmetric triangular blockade deformation with an exact three-sublattice revival tower

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Three-sublattice scar dynamics on the triangular Rydberg lattice](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12073)

**Full solution**. Deformation branch with an explicit weakness metric. The perturbation has arbitrarily small operator norm per site relative to PXP, is a sum of translates of one small finite-support operator, and preserves all lattice symmetries. Its range depends on the desired strength.

A local color test on a disk gives exact revivals from a short-range-entangled tripartite state arbitrarily close in local spatial average to the maximum-density pattern. The returning tower has logarithmic entanglement. A fraction tending to one of the initial spectral weight lies in a band where I prove a fixed local discrepancy from the microcanonical ensemble.

This is engineered constrained dynamics. It does not decide the undeformed model. The weakness is in operator norm per volume and in norm of the translated density. It is not small in maximum change of a conditioned flip or in the sum of norms of all terms meeting a site. A fixed few-body weak-coupling version remains open.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
