# PC-10798 · No-record propagation can enhance a spacelike source term in a finite-resolution detector

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do no-record propagation corrections suppress spacelike QTP transients?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10798)

**Full solution**. No model-independent suppression. Explicit two-bin first-click probability with all final field states summed, for compact heralded sources. Also the separate unconditioned local-source case.

The first correction to the vacuum-subtracted one-particle signal has sign controlled by a quadratic in two spacelike propagator amplitudes. It is positive for some compact sources even including the final interaction correction. For a deterministic local unitary source the strictly local inclusive signal is unchanged from vacuum at every order.

The examples use spacetime smearing, a degenerate probe and a finite readout period. They do not predict the sign for an arbitrary fixed apparatus, nor do they allow faster-than-light communication.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
