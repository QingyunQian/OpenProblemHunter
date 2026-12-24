# PC-1389 · A scalar endpoint optimum and convergent finite formula for the thermal transfer frontier

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Finite-rate dissipation versus fidelity for thermal-noise quantum state transfer](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1389)

**Partial result**. An exact seven-real-variable reduction and scalar trace-offset objective for the thermal transfer frontier under bounded measurable real controls, positive finite temperature, and the local up/down Lindblad generator of the question, together with a corrected convergent finite-word enclosure. The limiting discretization is a general control-affine convergence statement and does not compute a certified numerical frontier or closed elementary waveform for specific parameter values.

The spectrum determining entropy production collapses to a single endpoint trace offset with fixed determinant, giving an explicit scalar objective whose extrema lie at the smallest or largest feasible offset. A seven-real-variable affine recursion with a corrected vanishing fidelity padding (`2U/n` control-rounding bound from the row-sum-2 control matrix) encloses the reachable offset set at each mesh and converges to the sharp value in the limit.

The finite-word formula can be expensive, provides outer bounds and convergence rather than a uniform rate or evaluated numerical frontier for specific parameters, and does not cover phase recovery unless explicitly selected. The program checks the reduced equations, the scalar entropy formula, and the corrected `2U/n` row-sum and Duhamel rounding bounds directly against the four-level generator.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
