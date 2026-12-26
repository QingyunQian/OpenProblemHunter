# PC-2937 · Thermal history encoding at bounded term norm and a decoder support obstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Encoding a quantum circuit history in a local Hamiltonian's Gibbs state](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2937)

**Partial result**. Partial result for a unary history with bounded individual term norm and polynomially growing incident strength. An explicit Gibbs marginal estimate and a separate converse concern different strength and readout requirements.

At any fixed $`\beta>0`$, private spins give inverse-polynomial trace error for raw snapshots at polynomial cost, with term locality at most six. For the identity history a physical implementation of each logical flip must touch sufficient total interaction strength for constant joint probability of acceptance and the all-zero answer. The proof bounds the costs even for unequal supports.

[Elizabeth Crosson, Universal quantum computation in thermal equilibrium, PIRSA 18010085 (2018)](https://pirsa.org/18010085) ([slides](https://pdf.pirsa.org/files/18010085.pdf), pp. 2, 15–18, 20) already announced a finite-temperature history encoding with bounded-strength local terms and polynomial overhead, in joint work with Tomas Jochym-O’Connor and John Preskill. The slides describe local clocks, dressed stabilizers, a self-correcting code, coherent measurement and classical post-processing. They outline a code-based argument below a thermal threshold. The abstract’s interaction-strength wording does not by itself specify an incident-norm sum, and I have not established a quantitative equivalence of that construction to the raw trace-distance test here. I make no priority claim for the general idea or assertion that bounded-strength encoded recovery is open.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
