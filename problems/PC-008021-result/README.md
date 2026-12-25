# PC-8021 · A five-halves thermal pairing scale for the nickelate corner pocket and a test against a filling-only model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Pairing role of the zone-corner electron pocket in La₀.₈Ca₀.₂NiO₂](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8021)

**Partial result**. An analytic pocket-size and temperature diagnostic for smooth tetragonal d-wave pairing, with the measured filling as input. It distinguishes the pairing kernel from condensate weight without claiming an experimental band assignment.

For a regular three-dimensional A pocket the logarithmic thermal derivative of its projected pair susceptibility scales as $`T^{5/2}F(\mu_\beta/T)`$. In the degenerate regime its coefficient scales as pocket density to power $`5/3`$, while the induced gap scales as density to power $`2/3`$. An alpha-only kernel can match a transition at one doping despite a nonzero induced gap.

The small-pocket theorem assumes a scalar intraband B1g gap smooth in lattice momenta, weak coupling and nonsingular transfer. The size asymptotic need not be accurate at the measured volume. It would fail for an allowed constant gap, orbital degeneracies with different transformation laws, or a separate near-critical pocket.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
