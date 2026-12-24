# PC-2921 · Closed all-trial risk for an entangled two-bin receiver under thermal loss

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Precision of all-transmitted entangled-photon ranging under loss and background noise](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2921)

**Partial result**. A binary prior with calibrated separation and one photon per rail. I evaluate an explicit entangled receiver at every loss and occupancy and compare with a lower bound for independent inputs.

For two rails with transmission 0.9 and bath occupancy 0.002 the balanced bin state gives normalized risk below 0.20, against at least 0.3025 for independent photons. The new risk formula is minimized within the family by maximal entanglement. Nonmaximal examples also beat the product bound.

The receiver returns a midpoint on every out-of-code event. The formula is an achievable risk. The global optimum for arbitrary thermal loss, arbitrary priors and other bandwidth models is not determined.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
