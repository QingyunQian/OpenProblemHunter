# PC-6935 · A one-bin coherent return changes the Mach-Zehnder Fisher information from linear to quadratic

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Interferometric quantum Fisher information from emitters with delayed feedback](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6935)

**Full solution**. Existence for a periodically driven finite-level emitter with a lossless return rail and a collected rail of the same waveguide. Fixed delay, fixed gates, unentangled vacuum inputs and constant-probability terminal selection.

Two independent identical sources give $`F_Q=n^2/2+11n/2+O(n^2 2^{-n/2})`$ with mean total photon number $`n+O(n2^{-n/2})`$. Disconnecting the loop with the same controls and collecting its entire output gives $`F_Q=6n+O(1)`$. The coherent memory is a single recirculating vacuum/one-photon mode. No measurement is made during the drive.

This is a controlled waveguide collision model. A passive partially reflecting mirror on a continuously driven two-level atom is a more restrictive problem. The construction needs a coherent nonmixing sector, mode selectivity, a shared optical phase convention and negligible loss at arbitrarily many returns.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
