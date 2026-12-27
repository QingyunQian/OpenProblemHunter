# PC-015825 · scope and checks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The question is the optimizer geometry for a mean loss budget in the small-error limit. The theorem in the accompanying proof gives necessary and sufficient conditions at the upper bound $(d-1)/d^2$. It supplies the equality classification for every no-ETF pair where this value is known to be attained. It gives no value at $(3,5)$ or finite-error optimum.

## Prior results

* [Mayer and Knill](https://arxiv.org/abs/1805.04491) pose the probe design problem. [Lin and Li](https://arxiv.org/pdf/2611.40682), particularly Theorem 2, treat the variance gap and its equiangular tight frame bound. [Fickus, Jasper and Mixon](https://arxiv.org/abs/2605.28738) give the ETF nonexistence interval containing $(3,8)$.
* The preceding Physics Commons result located in the official record and GitHub issue search is [Jiang Han, issue 7197](https://github.com/OpenRSI-Foundation/physics-commons/issues/7197). The upper bound, weight construction in Section 1 and cyclic flat examples are due to [that manuscript](https://github.com/minalinsky0912/pc-15825-probe-geometry/blob/74ae6db27a6476948126b4b7217764679e4e36e6/README.md). This paper follows its Rayleigh inequalities through equality. The further steps are the abelian algebra characterization using a positive residual, the resulting block moment criterion in both directions, and the nonsplit optimum at $(3,8)$.
* [Iosue et al.](https://arxiv.org/abs/2311.13479) study projective toric designs, relevant to the fully split branch. The classification also permits higher-dimensional blocks. A source search cannot rule out all other priority claims.

## Verification and assistance

Run `python3 verify.py` with standard Python and assertions enabled. A single-CPU remote run produced

```text
PASS Q8 spinor and Bloch moments, 81 residual and reshuffling entries, 6 cyclic frequencies
```

The code works over integer tuples representing $\mathbb Z[\sqrt3,i]$ and clears the normalizations. It checks all spinor and Bloch moment tests, separately checks the fourth-moment operator and commutant identity on matrix units for the example, and verifies the distinct cyclic differences. The necessity theorem is analytic.

OpenAI Codex assisted with the literature comparison, proof development, writing and verification program.
