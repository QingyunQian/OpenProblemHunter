# PC-5619 · All-order causal pinch law and a regular fixed-density static expansion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5619) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For the real travelling wave switched on as exp(ηt), the order ℓ=m+2j positive harmonic has a nonzero η^(−2j) leading term for every j≥1, q≠0 and real Ω≠0. I give its coefficient and a finite algorithm for the entire Laurent principal part. At static fixed density all poles are removable by simplex divided differences and an even chemical potential recursion.

The walk proof isolates exactly the nearest-neighbour crossings responsible for secular growth. It supplies an evaluable replacement for an ordinary switch-independent susceptibility and the separate equilibrium coefficients at every allowed order. For an input 2h cos, the static first harmonic at cubic order tends to (g″)²/g′−g‴/2 with g the unperturbed density as a function of chemical potential.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Infinite volume before switch removal. The result concerns the collisionless gas. The cubic long-wave comparison gives a factor of three multiplying the reduced quartic kernel where (A7) of the cited version displays one. The proof includes the convolution and an independent classical limit. For an input A cos divide the h coefficient by 2^ℓ.

## Sources

[Harmonic theory](https://arxiv.org/abs/2303.09223), [Green functions](https://arxiv.org/abs/2410.01845), [static DFT preprint v2](https://arxiv.org/pdf/2512.07457v2), especially (25)–(30) and (A1)–(A7).
