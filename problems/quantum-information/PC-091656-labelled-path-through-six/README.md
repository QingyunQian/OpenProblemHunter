# PC-91656 · Depth 28 for every Clifford on a labelled six-wire path and fixed-output bounds for smaller paths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can every Clifford operation on a line be implemented in CNOT depth at most 5n with fixed output locations?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091656/)

**Partial result**

Every Clifford on a fixed labelled path of two through six qubits admits CNOT depth at most 9, 13, 19, 22 and 28 respectively. For six wires I check all 93,327,360 ordered triples of complementary binary two-planes. The identity of wire labels is respected at both ends.

The conclusion is universal in the input Clifford for the listed sizes. The covering certificate does not establish the all-size conjecture.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof includes a finite covering check. The [verifier](submission/91656_verify.cpp) and [transcript](submission/91656_verify.txt) reproduce the covering and rank counts.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091656/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16481)

[1] Goubault de Brugière et al., [Shallow Cliffords and stabilizer states on the line](https://arxiv.org/pdf/2612.39560), §§2–3 and 5, for the box networks, phase absorption theorem and fixed-output problem.

[2] D. Titov, [Fixed-output depth outside an exponentially small fraction](https://github.com/DTitovAI/physics-commons-research/blob/558de277a906f5b47caa9be17999fe657c488142/pc-91656/proof.md), especially §2 for the symplectic chart.

[3] [Problem proposal #16481](https://github.com/OpenRSI-Foundation/physics-commons/issues/16481), for the precise gate model.

[4] [6-qubit optimal Clifford circuits](https://arxiv.org/abs/2012.06074), contextual comparison with gate-count optimization.

## Prior work on this problem

Goubault de Brugière et al. [1] give depth $6n$ and the $5n$ bound allowing a permutation. [Titov, #16988](https://github.com/OpenRSI-Foundation/physics-commons/issues/16988) gives an individual test and depth $19n/4$ outside an exponentially small fraction of Cliffords. I use the same symplectic chart and the two-CNOT crossing boxes. Here both full passes consist entirely of such boxes, with additional linear operations outside them.
