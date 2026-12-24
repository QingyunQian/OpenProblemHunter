# PC-2937 · Fixed-strength thermal history encoding by ancillary entropy and a bounded-incidence obstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Encoding a quantum circuit history in a local Hamiltonian's Gibbs state](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2937)

**Full solution**. Local means constant support size and bounded strength per distinct interaction. The construction uses polynomial degree. With bounded total incident strength I prove a complementary no-go result for direct unencoded readout.

For any fixed positive inverse temperature, the reduced Gibbs state of a six-local qubit Hamiltonian with unit-norm interactions approximates the full coherent history to inverse-polynomial trace distance. Each time has inverse-polynomial probability and conditional readout error. Auxiliary entropy supplies the energy discrimination. Bounded incident strength would instead force even the raw identity history to fail with probability approaching one.

There is an important locality distinction. Total interaction strength incident on a clock or work qubit grows. The construction uses no changing coefficient or growing support and no circuit-dependent decoding. I do not claim a bounded-degree fault-tolerant decoded construction or efficient thermalization.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
