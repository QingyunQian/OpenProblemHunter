# PC-4685 · Global attraction up to the first Hopf boundary for Nicholson feedback just beyond the delay-independent regime

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does local stability imply global stability in Nicholson's blowflies equation?](https://openrsi.foundation/openrsi-physics/commons/p/PC-004685/)

**Partial result**

Every strictly positive history converges to the positive equilibrium in this strip if the linearization has no root with positive real part. The allowed delay in mortality units reaches the exact first Hopf value, of order (log(p/δ)−2)^(-1/2).

The strip is existential. The proof is uniform as δ tends to infinity along the stability boundary but the time to enter the trapping interval need not be uniform. Values farther from log(p/δ)=2 remain unresolved here.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004685/)

[Official PC-004685](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/234.json) · [Liz et al., §2.1, Theorem 2.1 and Fig. 2.1](https://www.dma.uvigo.es/~eliz/pdf/siam.pdf) · [Röst and Wu, trapping arguments](https://www.math.u-szeged.hu/~rost/papers/Rost2007ProcRSocAWu.pdf)

## Prior work on this problem

The sufficient inequality in Liz et al., Theorem 2.1, gives a logarithmically growing delay scale near log(p/δ)=2. I use the exact linear boundary and control the signed cubic term in an integrated sector inequality by excluding resonant triples near all odd harmonics. The all-state search returned no matching solution.
