# PC-6935 · Quadratic Mach-Zehnder information with a delayed branch qubit in a mandatory-reset source

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Interferometric quantum Fisher information from emitters with delayed feedback](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6935)

**Partial result**. A lossless gated collision model with mandatory complete emission and reset every round. Allowed drives are arbitrary prescribed local unitaries within each round, with fresh vacuum inputs and no persistent auxiliary quantum system. A single bin returns after a fixed delay.

Two independent identical sources give $`F_Q=n^2/2+11n/2+O(n^2 2^{-n/2})`$ with mean total photon number $`n+O(n2^{-n/2})`$. Disconnecting the loop with the same controls and collecting its entire output gives $`F_Q=6n+O(1)`$. The coherent memory is a single recirculating vacuum/one-photon mode. No measurement is made during the drive. The specific linear coefficient refers to the fixed swap schedule. More generally every no-return drive subject to mandatory reset has $`F_Q\le16\langle N_{\rm tot}\rangle`$. If the emitter can retain its branch qubit, omitting the swaps gives the very same quadratic signal without feedback. General delay and drive conditions and continuous two-level operation remain open.

This is a controlled waveguide collision model. A passive partially reflecting mirror on a continuously driven two-level atom is a more restrictive problem. The construction needs a coherent nonmixing sector, mode selectivity, a shared optical phase convention and negligible loss at arbitrarily many returns.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
