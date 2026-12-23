# PC-90675 · A strict quenched entropy gain for every finite q by tilting alternate Haar layers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[KPZ fluctuations of entanglement in a Haar random circuit: prove or disprove the t^{1/3} Tracy–Widom law of Zhou and Nahum for the Rényi-2 entropy at fixed q](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90675)

**Partial result**. Milestone 2 for every integer $`q\ge2`$ in the specified open brickwork circuit.

Write $`a=2q/(q^2+1)`$. There are explicit $`c_q>0`$ and $`C_q<\infty`$ such that $`\mathbb E[(Z_2(t)/a^t)^{1/2}]\le C_q e^{-c_q t}`$. This gives a strict increase over $`-\ln a`$ in the liminf of the mean entropy per layer and an exponential lower-tail estimate.

No claim about a speed limit existing, a variance exponent or a Tracy–Widom law. The constants are deliberately conservative.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
