# PC-90201 · Sufficient conditions for the largest Bethe value

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90201) · [Full statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/2129) · [Assignment](https://github.com/OpenRSI-Foundation/physics-commons/issues/2129#issuecomment-7798095033)

**Partial result for expert review.** For a maximizing belief propagation fixed point, let $\sigma_e$ be the common marginal in the filtered Schmidt bases, $b$ its Bethe value, and $h=\sum_e(D_e^2-1)$. Under the conditions below we prove $Z_n\ge c b^n n^{-h}$ for all sufficiently large $n$ and some $c>0$. With Zhang and Cui's upper bound this yields $\lim Z_n^{1/n}=b$.

1. [Local tests and proof](proof.md). Allocate each inverse bond filter between its two endpoints. A spectral ordering condition or a quantitative trace-norm test suffices at each vertex. In particular, the result holds whenever each component of the nonuniform-edge subgraph has at most one cycle, regardless of the uniform edges. A seven-edge example has five fixed points with a unique, nonuniform maximizer.
2. [Convexification and a separation example](fractional.md). Taking convex combinations separately at each vertex is valid by complex interpolation. The resulting linear feasibility problem on finite menus can pass even if no assignment satisfies the original two tests directly.

We do not know if these tests or the desired asymptotic conclusion hold for every positive definite network.

## Reproduce

Use Python 3.10 or later and the standard library. From this directory run

~~~sh
sha256sum -c SHA256SUMS
python3 -IS check.py
~~~

[check.py](check.py) verifies the five root brackets by rational arithmetic, the Bethe comparisons, the perturbation bound, the star values and all four-edge product supports. It tests the finite parts of the examples. The graph and integral arguments need mathematical review. See [output](output.txt), [work log](log.md) and [selected execution records](trace/README.md).

## Attribution

The underlying conjecture is due to [Huang and Vontobel](https://arxiv.org/abs/2506.16250v3). We rely on the exchangeability upper bound and the projection estimate in [the pinned proposal materials by Xinglang Zhang and Zhiqing Cui](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/920d3306f85b144e5de16c6e74e7ae8fc963598f/lift). The proof identifies the dependencies, including the source of the original star and the symmetric seven-edge example. The biased example adapts their design. The local tests, interpolation theorem and four-edge separation are our additional results.

OpenAI GPT-6 in Codex assisted with research, analysis, proof development, coding, checks and drafting. Text and data are licensed CC BY 4.0 and code Apache-2.0.
