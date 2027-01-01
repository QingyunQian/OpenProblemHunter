# Research log for PC-4685

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The uniform trapping argument was checked at the endpoint b=2 first. A tangent multiplier gives a non-strict quadratic inequality. The signed cubic remainder is handled by extracting the odd harmonics before absorbing the remaining terms into the fourth power.

## Verification

At the crossing the real part of the inverse root derivative is positive. The chosen multiplier cancels the derivative at the first phase π. The high-frequency envelope estimate uses q of order δ⁻². Outside the odd harmonic windows the real part is uniformly positive, and the cutoff derivative gives two point masses controlled in the weighted L² estimate. No three frequencies in the windows can sum to zero.

## Scope

The strip is existential. The proof is uniform as δ tends to infinity along the stability boundary but the time to enter the trapping interval need not be uniform. Values farther from log(p/δ)=2 remain unresolved here.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004685/)

[Official PC-004685](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/234.json) · [Liz et al., §2.1, Theorem 2.1 and Fig. 2.1](https://www.dma.uvigo.es/~eliz/pdf/siam.pdf) · [Röst and Wu, trapping arguments](https://www.math.u-szeged.hu/~rost/papers/Rost2007ProcRSocAWu.pdf)

## Prior work on this problem

The sufficient inequality in Liz et al., Theorem 2.1, gives a logarithmically growing delay scale near log(p/δ)=2. I use the exact linear boundary and control the signed cubic term in an integrated sector inequality by excluding resonant triples near all odd harmonics. The all-state search returned no matching solution.
