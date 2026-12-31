# PC-91522 · Almost sure GKL classification up to minority density 1/4 with a stretched-exponential tail

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the one-dimensional GKL rule select the majority phase for every nonzero Bernoulli bias?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091522/)

**Partial result**

I prove $q_t(p)\le C\exp(-c\sqrt t)$ uniformly on $0\le p\le 1/4$ with absolute $c,C>0$. In particular every fixed finite window almost surely settles to zero. Reflection and spin exchange give the other phase for $p\ge3/4$. This replaces the explicit $1/576$ eroder guarantee by $1/4$ via ordered encounter trees and an exact rational certificate.

The intermediate minority densities strictly between 1/4 and 1/2 remain open. No monotonicity of the GKL dynamics in the initial configuration is used.

## Reproduction

In submission/ run `python3 verify.py` with Python 3.12 and GNU g++ supporting C++17 and unsigned 128-bit integers. It builds the width-32 histogram from source and checks the interval certificate in rational arithmetic. The independent Python generator checks every histogram entry through width 19. `--reuse` applies only if the histogram has already been generated. See [solution.md](submission/solution.md) for the infinite-volume argument.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091522/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15286)

[Bušić et al., Conjecture 1](https://arxiv.org/abs/1111.4582) and [Taati, Theorem 1 and Corollary 2](https://arxiv.org/pdf/1502.06471). I use the deterministic $2w$ extinction theorem quoted by Taati and compare against his explicit range.
