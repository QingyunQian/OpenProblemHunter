# PC-1389 · A scalar endpoint optimum and convergent finite formula for the thermal transfer frontier

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Finite-rate dissipation versus fidelity for thermal-noise quantum state transfer](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1389)

**Full solution**. The sharp minimum for every reachable specified fidelity with bounded measurable real controls, positive finite temperature and the local up/down Lindblad generator of the question. The answer is a limit of finite maximizations with explicit enclosures, not a closed elementary waveform.

The spectrum determining entropy production collapses to a single endpoint trace offset with fixed determinant. The entire reachable set of this scalar at fixed fidelity is the intersection of explicit finite interval unions. A seven-real-variable affine recursion, with a vanishing explicit fidelity padding, gives the sharp value even at boundary fidelities and has optimizing controls as subsequential limits.

The formula can be expensive. Finite meshes provide outer bounds and convergence, not a uniform rate on the exact fidelity fiber. No phase correction is included unless explicitly selected. The program checks the reduced equations directly against the four-level generator.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
