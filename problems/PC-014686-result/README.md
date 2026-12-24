# PC-14686 · A double local support test certifies a direct encounter even with prior entanglement

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Coincidence criterion for quantum subsystems that are already entangled](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14686)

**Full solution**. A sufficient condition from the two-body reduced trajectory, allowing both parties to be mixed and entangled with earlier partners. There is also a finite-window version with an explicit error budget.

Simultaneous leakage into two locally empty sectors has quadratic probability onset for a direct interaction but at most quartic onset for any bounded Hamiltonian made of terms individually missing one of the parties. A nonzero quadratic coefficient lower-bounds the joint coupling norm squared.

The guarantee assumes a specified tensor splitting and regular unitary dynamics. A simultaneous many-body term touching both parties counts as direct, and a pairwise Hamiltonian gives a literal edge certificate. A silent test is inconclusive, especially for full local rank.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
