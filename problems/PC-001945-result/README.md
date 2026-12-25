# PC-1945 · Conditional two-packet depletion in a fermionic antenna model with calibrated linear ports

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonlocal spatial correlations in two-photon plasmonic absorption](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1945)

**Partial result**. Partial result for assumed loss profiles and an impulsive fermionic model. A geometry-resolved nonlocal electromagnetic calculation and derivation of the loss profiles remain open.

The two-lobe optical loss profile $`f_i`$ is an input. For matched packets it drops out of the two-photon formulas because each original antenna acts on one lattice site. The linear reference is an input-output calibration to the microscopic one-packet probabilities. It is not computed from the geometry. At one-cell separation and delay $`\hbar/J`$ the second signal falls from 0.25 to about 0.188 in the single-site example. A two-site orbital extension yields immediate depletion even at ordered zero delay.

This is a mode-resolved effective nanostructure with negligible relaxation during the delays, not a material-specific prediction for a homogeneous metallic half-space. Distinguishability and the definition of a recorded loss matter.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
