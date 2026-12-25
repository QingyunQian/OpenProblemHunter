# PC-2937 · Thermal history encoding at bounded term norm and a decoder support obstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Encoding a quantum circuit history in a local Hamiltonian's Gibbs state](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2937)

**Partial result**. Partial result at bounded norm per distinct term, using polynomial total incident strength. A construction with bounded total strength per qubit and a general encoded recovery remains open.

Private ancillas yield inverse-polynomial accuracy on the retained history at fixed positive inverse temperature. Each term is six-local with bounded norm. The sum of incident norms on an active work or clock qubit grows polynomially. Bounded total incident strength rules out constant acceptance with accurate raw readout of the identity history. The obstruction extends to decoders with small backward support for logical bit flips.

There is an important locality distinction. Total interaction strength incident on a clock or work qubit grows. The construction uses no changing coefficient or growing support and no circuit-dependent decoding. I do not claim a bounded-degree fault-tolerant decoded construction or efficient thermalization.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
