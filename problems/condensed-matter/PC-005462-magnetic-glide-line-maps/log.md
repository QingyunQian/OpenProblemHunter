# Research log for PC-5462

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The two line gaps were flattened separately and checked against the real Bott models. The mixed-endpoint path calculation resolves an extension that group orders alone cannot decide. The product formula then treats each commuting mirror by a split kernel.

## Verification

The displayed sewing indeed gives u(−x) times the conjugate of u(x) equal to e^(−ix) I. The real and quaternionic endpoint ranks have factors 1 and 2. An interior loop has even reflected winding, while the displayed half-path changes phase by π. The endpoint parity detects η in degrees −1 and −5. The two- and three-dimensional groups follow by enumerating subset shifts.

## Scope

The question asks for explicit crystalline settings without fixing a universal space group. This is a full calculation for the specified family. It does not purport to tabulate all possible magnetic space groups, adjoint constraints or projective cocycles.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005462/)

[Official PC-005462](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/273.json) · [Posing paper](https://arxiv.org/pdf/2509.06879) · [Earlier complex-linear result #285](https://github.com/OpenRSI-Foundation/physics-commons/issues/285) · [Gap flattenings](https://arxiv.org/abs/1812.09133) · [Doran, Méndez-Diez and Rosenberg on Real sign choices](https://arxiv.org/pdf/1306.1779) · [Real Bott coefficients](https://math.berkeley.edu/~fengt/282C.pdf)

## Prior work on this problem

Titov, [Commons #285](https://github.com/OpenRSI-Foundation/physics-commons/issues/285), computes complex-linear cyclic groups with optional screw or glide. I treat antiunitary sewing and also noncyclic groups of independent mirrors. The opposite-sign circle groups themselves are classical, as in Doran, Méndez-Diez and Rosenberg. The calculation below identifies the two maps, including the integral extension and explicit endpoint generators, in the crystalline settings specified here.
