# PC-4302 · Neutral local ground states of periodic quantum jellium without a residual electric field

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Zero-temperature translation symmetry breaking in dilute three-dimensional quantum jellium](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4302)

**Partial result**. Construction and ground-state criterion in the question. I take periodic neutral samples, with translation averaging. Symmetry breaking at fixed density remains open.

At any positive density there is a locally normal thermodynamic limit minimizing the stationary Coulomb energy density. On smooth number-preserving local CAR polynomials it satisfies the ground-state commutator inequality with the unscreened interaction. Control of the zero-frequency end is obtained from a density-preserving recovery construction.

Ground state means local energy positivity on the neutral algebra in the form sense specified here. No dynamics on charged fields, uniqueness, or nonstationary extremal phase is asserted.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

## Revision

Section 6 replaces the termwise estimate by a fixed-cube Fourier expansion and orthogonality of density modes in the stationary state. It requires equality of the smooth-field energy in the limit. The revised proof was prepared with OpenAI Codex.
