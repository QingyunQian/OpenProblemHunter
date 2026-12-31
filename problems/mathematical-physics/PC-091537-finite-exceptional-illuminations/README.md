# PC-91537 · Only finitely many bad second illuminations for each first pattern, including in three dimensions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do two nonparallel incident plane waves determine a sound-soft obstacle with any number of components?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091537/)

**Partial result**

For every realizable first complex far field, all but finitely many second directions separate every pair of its candidate obstacles simultaneously. This holds for the stated $C^2$ class in both dimensions. With $m$ the Dirichlet count through $k^2$ of a containing ball determined by the first data, there are at most $L=2^{\lfloor m/3\rfloor}$ candidates and at most $\binom L2\max(0,\lfloor(m-1)/2\rfloor-1)$ exceptional nonparallel direction axes.

This gives a two-illumination protocol with probability one for every target even in 3D, after any fixed first illumination. Whether the finite exceptional set is empty for every pattern remains open.

## Reproduction

Run `python3 verify.py` with the standard library in submission/. This audits the finite spectral counts and sample directional independence. The general proof appears in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091537/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15273)

[Wu and Yang, §7](https://arxiv.org/pdf/2612.38266) for the question and the planar arc argument. [Yin, Proposition 2 and §8.1](https://arxiv.org/pdf/2612.35174) for the subdivision of analytic planar families. [Kenig and Zhao, Theorem 1.1](https://arxiv.org/pdf/2107.06324) for the quantitative harmonic expansion at Dini walls. I also checked [Diao, Liu and Tao](https://arxiv.org/pdf/2612.39303) on related single-pattern rigidity.
