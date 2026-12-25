# PC-11736 · Antibunched transport light with a finite double occupation in arbitrarily large disordered spin ensembles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonclassical cavity light from two-terminal injection and extraction of spin excitations in a disordered emitter ensemble](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11736)

**Full solution**. Existence and a sufficient regime with the allowed photon leak. Equal microscopic couplings, two spectrally selected contacts, nonzero terminal current, a many-spin stationary-state estimate and a large-N disorder protocol. No coherent drive.

In Purcell units take pump $`4`$, drain $`1/2`$. With isolated near-degenerate terminals the leaking light approaches $`g^{(2)}(0)\simeq0.396`$, while simultaneous excitation of both terminals has probability about $`0.045`$. Neither disappears as the ensemble grows. I give finite-size sufficient inequalities and an iid sampling design with nonvanishing success probability if the terminals can be selected.

A sufficient window, not a phase diagram. The sample design uses spectral addressability, dilute resonant clusters and scale separation. It does not predict typical behavior for fixed unselected contacts in a fixed-width flat distribution, extensive excitation or fixed collective coupling. The rate powers are deliberately conservative.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
