# PC-9537 · Why two variance laws give similar near-wall fits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009537/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The streamwise stress budget sets the curvature of the variance through a near-cancellation. Reconstructing it from channel DNS shows how rapidly the balance changes even in a band where the two fitted profiles nearly coincide. A bound on their separation holds in all three geometries, independently of the budget closure.

Run `python3 -B verify.py` with NumPy and access to the three linked Lee–Moser data files. The script also accepts those files alongside it under their original names. The checks use 69 common grid points in the band 20 ≤ y⁺ ≤ 140. Original DNS files remain with their providers.

For a separate offline data directory use `LM_DATA_DIR=/path/to/data python3 -B verify.py`. When this option is set, all three files are required there and no download is attempted. The program checks SHA-256 over the selected 69 rows of each table, in original order and including all columns, serialized as row-major little-endian IEEE binary64. Thus whitespace, comments and rows outside the test band do not affect the digest.

| Input | SHA-256 of selected rows |
|---|---|
| LM_Channel_5200_RSTE_uu_prof.dat | `1e4d33e213fbde0baeb5b28389e02ca3c7f3f979c2ae95d3d72e5eed88fd81c1` |
| LM_Channel_5200_mean_prof.dat | `18de4d02a11bcdcba1698776d7e1b700b41397da29293216c086d1a2ca4cd0f2` |
| LM_Channel_5200_vel_fluc_prof.dat | `df6cf6f39b653396f2cf437db23f60e31935b5be5875853d11bf1ddb95e14285` |

## Sources and scope

- [Nagib, Reconsiderations about inner layer of wall-bounded flows, §IV](https://arxiv.org/pdf/2505.18718), for the band and fitting puzzle.
- Myoungkyu Lee and Robert D. Moser, *Direct numerical simulation of turbulent channel flow up to Reτ = 5200*, J. Fluid Mech. 774 (2015), 395–415. [DNS archive](https://turbulence.oden.utexas.edu/channel2015/content/README_2015.html), [mean](https://turbulence.oden.utexas.edu/channel2015/data/LM_Channel_5200_mean_prof.dat), [variance](https://turbulence.oden.utexas.edu/channel2015/data/LM_Channel_5200_vel_fluc_prof.dat), [streamwise stress budget](https://turbulence.oden.utexas.edu/channel2015/data/LM_Channel_5200_RSTE_uu_prof.dat).
- [A spectral model for the wall-normal distribution of velocity variance in turbulent wall layers](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/spectral-model-for-the-wallnormal-distribution-of-velocity-variance-in-turbulent-wall-layers/200CFBFE5943AFFFBC4D1BC5940415D3) for complementary scale-resolved pipe evidence.

Text and data CC BY 4.0. Code Apache-2.0.
