# PC-6856 · A self-resetting dissipative tape gives hardness from BQEXP versus BPEXP

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6856) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Assuming BQEXP is not contained in BPEXP, I construct fixed nearest-neighbor jumps with a unique polynomially mixing steady state whose one-site output is classically hard at inverse-polynomial precision. The chain length is the only input.

An irreversible finite controller counts the length, computes on a quantum tape and cyclically resets all tracks. Independent unary counters bound the time to reset even with corrupted program data. Sampling a unique pre-reset phase costs only a polynomial in the chain length.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

Conditional on the stated non-translation-invariant complexity assumption. As usual for a bond-only generator, sizes start at n=2. If n=1 is literally required the empty sum cannot have a unique state in nontrivial dimension.

## Sources

[Dünnweber et al., especially Sec. IV A and footnote 3](https://arxiv.org/abs/2612.05978), [original open-system context](https://doi.org/10.1103/PhysRevX.15.021017). I use the former's boundary marker and change the controller and computation.
