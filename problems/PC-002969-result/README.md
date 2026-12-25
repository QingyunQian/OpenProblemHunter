# PC-2969 · Critical box crossings for uniform Bargmann–Fock coefficients via a growing-window coupling

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Critical box crossings for a Bargmann–Fock series with uniform coefficients](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2969)

**Full solution**. The two-sided estimate for the positive left-to-right crossing of the specified rectangle for every sufficiently large real scale.

I prove a uniform coupling to the Gaussian field with error smaller than any fixed inverse power on windows where at least one coordinate is macroscopic. It includes strips touching an axis. A small shift of finitely many Gaussian means then transfers a positive crossing and a transverse negative crossing, giving both bounds.

This proves the requested box estimate. It does not claim a conformal scaling limit or total variation convergence of the random analytic functions. The finite checks illustrate estimates used in the proof.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
