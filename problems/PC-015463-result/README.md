# PC-15463 · Heralded qudit teleportation at 2/d² for every odd d at least five with d minus two auxiliary photons

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Optimal success probability of linear-optical high-dimensional Bell measurements for qudit teleportation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15463)

**Improvement of the published record**. A better construction under the arbitrary entangled auxiliary-state option, with a matching upper bound for bin-preserving interferometers at the minimum photon budget.

Three-port Fourier mixers and a five-bin phase pattern give $`2/d^2`$ for every odd $`d\ge5`$. For $`d=5`$ this raises $`1/15`$ to $`2/25`$ using three auxiliary photons. Every accepted record needs just a known unitary correction. This success probability is optimal when each signal mode stays in its own bin, even allowing arbitrary auxiliary modes within bins.

This is the heralded teleportation criterion in the problem. The successful effects need not identify members of a preassigned orthogonal Bell basis. The unrestricted optimum, the unentangled auxiliary problem and dimension three are separate questions.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
