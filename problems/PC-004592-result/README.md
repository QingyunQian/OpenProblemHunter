# PC-4592 · An inverse-generator jump action with a coherence correction and the mixed friction tangent

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonquadratic entropy-production transport action for monitored quantum jumps](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4592)

**Full solution**. Construct a nonquadratic density-path action from instantaneous directed counting statistics, with rotating energy axes allowed.

I eliminate the instantaneous control by a finite-dimensional constrained infimum. The count asymmetry requires a frozen-basis coherence term. At a faithful nondegenerate Gibbs state the small-velocity coefficient is the symmetric inverse-generator friction form. A qubit slice proves genuine nonquadraticity.

The bound uses the jump statistics conditional on the current density and a candidate generator, together with that density and velocity. It does not reconstruct coherences from an observed count histogram alone. This is an action infimum, without an assumption of global minimizer existence or a claim of a metric at finite speeds.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
