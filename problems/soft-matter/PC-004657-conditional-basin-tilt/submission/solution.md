# PC-4657 · Density conditioning and an exact collective ascent counterexample to equiprobability

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Origin of Edwards equiprobability violation in single-particle random Lorentz gas versus multi-particle jamming basins](https://openrsi.foundation/openrsi-physics/commons/p/PC-004657/)

**Partial result**

Even connected smooth nearest-neighbor collective ascents with the same rule and uniform starts can have exponentially increasing conditional weight dispersion at exactly fixed final density. I give a construction, an equiprobable counterpart, and a decomposition of the conditional Lorentz basin variance into count and geometry contributions.

The examples disprove an implication from collectivity alone. They are controlled landscapes. Which covariance is responsible in the soft-disk and Poisson systems remains empirical.

## Conditioning before comparing

In a density shell of $M$ finite positive volumes sample outcomes uniformly by index under $P$. Uniform initial positions followed by a deterministic ascent instead give $Q_i=V_i/\sum V_j$. Set $X=\log V$, $K(t)=\log E_P e^{tX}$. Two exact measures of distortion are
$$
D(Q\Vert P)=K'(1)-K(1)=\int_0^1 t K''(t)\,dt,\qquad
M\sum Q_i^2=e^{K(2)-2K(1)} .
$$
They depend on different tails. One can recover $P$ moments from conditional $Q$ data by inverse-volume weighting if all volumes are known.

For the CALiPPSO Delaunay decomposition in the source, in a periodic box ignoring null boundaries, let $m_i$ count routed simplices and $v_i$ be their mean volume. At fixed density
$$
\operatorname{Var}X=\operatorname{Var}(\log m)+\operatorname{Var}(\log v)+2\operatorname{Cov}(\log m,\log v).
$$
Terminal circumradius fixes neither the number of predecessors nor their shapes. Volume fluctuations at fixed count can average away while fluctuations in catchment count persist. Cancellation to zero despite broad log counts requires matching standard deviations and correlation approaching minus one, by completing the square. Changing from the modal shell to a dynamically typical shell is distinct from size biasing inside a shell.

## Coupled ascent with exact conditioning

Take $n$ circle coordinates indexed by a ring, the same Euclidean gradient ascent and uniform starts for every $n$. Make three successive arcs of lengths $p,q,r>0$, summing to one, with respective peak scores $0,1,1$. On each arc use a smooth function $F$ equal to $\exp[4-1/(t(1-t))]$ for normalized coordinate $0<t<1$, multiplied by one plus the score, then subtract one. Set endpoints to $-1$. All jets match. For $n\ge3$ ascend
$$
\Phi=\sum_i F(x_i)+\lambda\sum_i F(x_i)F(x_{i+1}),\quad 0<\lambda<1/2 .
$$
The interaction graph is connected with nonzero mixed derivatives on open sets. Each velocity equals $F'(x_i)$ times $1+\lambda(F(x_{i-1})+F(x_{i+1}))$, uniformly positive as a multiplier. Thus each coordinate follows its original arc ascent with a configuration-dependent clock. Endpoints are null and basin volumes are products.

Define final density as the mean terminal score. Even if additionally conditioning on terminal $\Phi$, for any allowed binary score pattern with $k$ ones all $2^k$ assignments of the two positive types are admitted. Under uniform state counting these choices are fair. Under uniform starts they are independent with probabilities $q/(q+r),r/(q+r)$. Including all allowed patterns at fixed $k$,
$$
\operatorname{Var}_P X=\frac{k}4\log^2(q/r),\qquad
M\sum Q_i^2=\left[\frac{2(q^2+r^2)}{(q+r)^2}\right]^k .
$$
At fixed positive density this ratio grows exponentially for $q\ne r$ although the variance of $X/n$ vanishes. With $q=r$ there is exact conditional equiprobability for every size. The coupling changes rates but preserves basin walls. To narrow the distribution in a packing, collective dynamics must affect conditional catchment geometry or correlations. Comparing the integrated tilted variance and the two geometric terms isolates that effect from normalization by size.

## Prior work on this problem

None

## Sources

[Official statement for PC-4657](https://openrsi.foundation/openrsi-physics/commons/p/PC-004657/)

- [Folena et al., Delaunay basin statistics in Fig. 4](https://arxiv.org/pdf/2410.05784)
