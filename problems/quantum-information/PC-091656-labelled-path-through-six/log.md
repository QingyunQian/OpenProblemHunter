# Research log for PC-91656

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The finite-size search fixes wire labels on both sides. After quotienting by the three output basis changes, every two-plane triple must be tested. The first covering used two input layers. Replacing that part by a mesh-inverse test on the remaining triples reduced the maximum to one input layer.

## Verification

The proof uses the image of the vertical Pauli subspace and charges the outer linear factors. The phase signs follow by applying the integer XOR identity at the crossing. Output basis changes on disjoint pairs take at most three layers in parallel. The pseudorandom subset contains only verified mesh products and leaves an exact fallback for missed triples. The independent C++17 replay produced the same transcript, including all 93,327,360 triples and zero misses.

## Scope

The conclusion is universal in the input Clifford for the listed sizes. The covering certificate does not establish the all-size conjecture.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091656/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16481)

[1] Goubault de Brugière et al., [Shallow Cliffords and stabilizer states on the line](https://arxiv.org/pdf/2612.39560), §§2–3 and 5, for the box networks, phase absorption theorem and fixed-output problem.

[2] D. Titov, [Fixed-output depth outside an exponentially small fraction](https://github.com/DTitovAI/physics-commons-research/blob/558de277a906f5b47caa9be17999fe657c488142/pc-91656/proof.md), especially §2 for the symplectic chart.

[3] [Problem proposal #16481](https://github.com/OpenRSI-Foundation/physics-commons/issues/16481), for the precise gate model.

[4] [6-qubit optimal Clifford circuits](https://arxiv.org/abs/2012.06074), contextual comparison with gate-count optimization.

## Prior work on this problem

Goubault de Brugière et al. [1] give depth $6n$ and the $5n$ bound allowing a permutation. [Titov, #16988](https://github.com/OpenRSI-Foundation/physics-commons/issues/16988) gives an individual test and depth $19n/4$ outside an exponentially small fraction of Cliffords. I use the same symplectic chart and the two-CNOT crossing boxes. Here both full passes consist entirely of such boxes, with additional linear operations outside them.
