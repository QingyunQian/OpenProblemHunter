# PC-4291 · Full-time Keplerian shear is invariant under finite branched translation covers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Keplerian shear for geodesic flow on compact translation surfaces](https://openrsi.foundation/openrsi-physics/commons/p/PC-004291/)

**Partial result**

For any finite branched translation covering $X\to Y$, the full weak $L^2$ limit in PC-4291 holds on $X$ if and only if it holds on $Y$, at the given flat metrics. This works without any weak mixing hypothesis on the directional flows. In particular it proves the requested limit at every fixed metric coming from a torus cover, including all square-tiled examples and their linear deformations.

A branched translation cover is locally a translation away from finitely many points. The limit uses area-distributed starting points and direction-dependent tests. No fixed-source equidistribution claim is made.

## Theorem

Let $\pi:X\to Y$ be a degree $d$ translation covering of connected compact translation surfaces, allowing arbitrary finite branching. Then **the full-time limit in PC-4291 holds on $X$ if and only if it holds on $Y$**.

Thus every finite branched torus cover has the limit, including every square-tiled surface. No weak mixing assumption is required. The argument even applies when the typical directional flow has many eigenfunctions.

Use complex $L^2$ and probability area measures $m_X,m_Y$. Write $\sigma$ for normalized angular measure, $U_t^\theta$ for pullback by straight flow at angle $\theta$, and $U_t$ for the operator on all angles together. By [Kerckhoff–Masur–Smillie](https://annals.math.princeton.edu/1986/124-2/p04) the flows on both surfaces are ergodic for almost every $\theta$. Thus conditional expectation in the question is spatial averaging at fixed angle. Indeed one can intersect the full-measure sets for rational times and use strong continuity on each fiber. The latter follows first for continuous functions by bounded convergence off the cone points, then by density.

Projection intertwines the flows almost everywhere and sends $m_X$ to $m_Y$, with uniform conditional measure on the $d$ sheets. Consequently the implication from $X$ to $Y$ follows immediately by lifting both test functions. Assume now that $Y$ has the limit.

## 1. Time graphs give compact operators in each direction

Take any sequence $t_n\to+\infty$. On $\mathbb S^1\times X\times X$ take a weakly convergent subsequence of the laws of
$$
 (\theta,x,T_{t_n}^\theta x),\qquad (\theta,x)\sim \sigma\times m_X.
$$
Here $T$ is the point flow and compactness ensures subsequences. Write $\lambda$ for the limit. Both angle-point marginals remain $\sigma\times m_X$. Projecting by $\pi$ on each point gives precisely
$$
                  \sigma\times m_Y\times m_Y .
$$
Indeed this holds on products of continuous tests by the assumed weak operator limit on $Y$, and finite sums of those products are uniformly dense.

Every measure over this projected law has density at most $d^2$ relative to $\sigma\times m_X\times m_X$. Over almost every projected triple the conditional reference measure gives mass $1/d^2$ to every lift, and any conditional probability gives each lift at most one. Denote the density by $k(\theta,x,x')$.

Consequently the weak operator limit along this subsequence on $X$ is
$$
 (Kf)(\theta,x)=\int_X k(\theta,x,x') f(\theta,x')\,dm_X(x').
$$
Convergence follows for continuous pairs directly and for $L^2$ pairs by density and the fixed marginals. Each $K_\theta$ is Hilbert–Schmidt and therefore compact for almost every angle. It preserves constants and the space $H=L^2_0(X,m_X)$ of spatially centered functions by the two marginals.

As a weak limit of $U_{t_n}$, $K$ commutes with every $U_s$. Thus $K_\theta$ commutes with $U_s^\theta$ almost everywhere, first simultaneously for rational $s$ by testing on a countable dense set of functions with arbitrary angular cutoffs, then for real $s$ by strong continuity.

## 2. A surviving compact part would supply measurable eigenfunctions

Suppose $K_\theta|_H$ is nonzero on a positive-measure set $A$ of ergodic directions. On $H$ the positive compact operator
$$
 B_\theta=(K_\theta|_H)^*K_\theta|_H
$$
has strictly positive norm there. Its top eigenspace is finite dimensional, nonzero and invariant under every $U_s^\theta$. There exists a measurable unit vector $f_\theta$ in this eigenspace that is an eigenvector for all $U_s^\theta$ simultaneously.

Here are details to justify the measurability assertion. All the operators have measurable matrix entries in a fixed countable orthonormal basis. The norm is a supremum on a countable dense set of unit vectors. The top projection on $A$ is the strong limit of $(B_\theta/\|B_\theta\|)^n$. Starting with this projection, enumerate the real and imaginary Hermitian parts of $U_s^\theta$ for rational $s$. At each step restrict the next Hermitian operator to the current finite-dimensional space and keep its top eigenspace. This is a measurable operation. For current projection $P$ and Hermitian part $D$, use the same power limit on $P(2I+D)P$ normalized by its norm. The shift ensures positivity on the current space. Commutation keeps every new subspace invariant under all the flows. The nested nonzero subspaces stabilize at each angle since there can be only finitely many dimension drops. Their limiting projection is measurable, and all rational times act by scalars there. Take the first basis vector with nonzero projection and normalize the projection. Continuity deals with all other times.

Extend $f_\theta$ by zero off $A$. On $A$ write
$$
 U_s^\theta f_\theta=c_\theta(s)f_\theta,\qquad |c_\theta(s)|=1.
$$
For each $s$ the scalar is measurable by taking an inner product. At each such angle it is a continuous character of real time. It is nontrivial by ergodicity and centering. Also $|f_\theta|=1$ almost everywhere on $X$ by ergodicity and unit normalization.

## 3. Transport the eigenvalue by multiplying over sheets

For $\theta\in A$ form a function downstairs by
$$
 F_\theta(y)=\prod_{x\in\pi^{-1}(y)}f_\theta(x).
$$
This is measurable by local enumeration of sheets away from the finite branch locus. Changing representatives on null sets does not affect it modulo null sets by the uniform disintegration. Set it to zero off $A$. Flow for a fixed time $s$ sends a regular fiber bijectively to the fiber over the flowed point for almost every $y$. The omitted trajectories meeting a branch value during that segment have area zero. Thus
$$
 U_s^\theta F_\theta=c_\theta(s)^d F_\theta=c_\theta(ds)F_\theta .
$$
It has modulus one on $A$ and is spatially centered there, since $c_\theta(ds)$ is still nontrivial as a function of $s$. In particular, for **every real $t$**,
$$
 \langle F_\theta,U_{t/d}^\theta F_\theta\rangle_Y
    = c_\theta(t)
    =\langle f_\theta,U_t^\theta f_\theta\rangle_X
 \quad(\theta\in A),
$$
with the inner product linear in the second entry. This rescaling uses the continuous-time hypothesis.

For any $L^2$ test $h$ upstairs set $a(\theta)=\langle h_\theta,f_\theta\rangle_X$ on $A$ and zero elsewhere. This is in $L^2(\sigma)$. We obtain
$$
 \langle h,U_t f\rangle_X
 =\int_A a(\theta)c_\theta(t)\,d\sigma
 =\langle \overline a F,U_{t/d}F\rangle_Y
 \longrightarrow 0
$$
by the hypothesis on $Y$, using integrated inner products at the two ends. Hence $Kf=0$. But
$$
 \|Kf\|^2=\int_A\|B_\theta\|\,d\sigma>0.
$$
This contradiction rules out all the centered part. Every subsequential limit is therefore spatial averaging. The arbitrary-sequence argument proves full-time convergence.

## 4. Consequence for torus covers

On $\mathbb R^2/\Lambda$, expand spatially in characters. For any nonzero dual vector $k$, the correlation of two angular coefficients in this mode is
$$
 \int a(\theta)\exp(2\pi i t\, k\cdot(\cos\theta,\sin\theta))\,d\sigma(\theta),
 \qquad a\in L^1(\sigma).
$$
Cutting at the two critical points and changing variable on the monotone arcs gives the Fourier transform of an $L^1$ density, tending to zero. The zero mode remains. Truncation and unitarity prove the $L^2$ conclusion. The theorem now covers all finite translation covers of flat tori, including arbitrary branching and every fixed linear deformation of these examples.

More generally one may descend through lower-genus translation quotients, since a nontrivial covering from genus greater than one lowers genus by Riemann–Hurwitz. The theorem leaves the fixed-metric question for higher-genus surfaces admitting no such quotient open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004291/)

[Thomine](https://doi.org/10.5802/ahl.42), §1.3, for the question. [Kerckhoff, Masur and Smillie](https://annals.math.princeton.edu/1986/124-2/p04), as stated for fixed surfaces by [Dozier](https://arxiv.org/pdf/1705.10847#page=4), for ergodicity in almost every direction. Related [#4945](https://github.com/OpenRSI-Foundation/physics-commons/issues/4945) and [#15820](https://github.com/OpenRSI-Foundation/physics-commons/issues/15820) concern density-one time statements. [#10440](https://github.com/OpenRSI-Foundation/physics-commons/issues/10440), [#14321](https://github.com/OpenRSI-Foundation/physics-commons/issues/14321) and [#16362](https://github.com/OpenRSI-Foundation/physics-commons/issues/16362) give generic metric and exceptional set results. Here the starting hypothesis concerns one specified metric and the conclusion holds at its pullback.

## Prior work on this problem

See [#16362](https://github.com/OpenRSI-Foundation/physics-commons/issues/16362) and its antecedents [#10440](https://github.com/OpenRSI-Foundation/physics-commons/issues/10440), [#14321](https://github.com/OpenRSI-Foundation/physics-commons/issues/14321) on varying the metric. This result compares two specified metrics under a cover and proves the full time limit on every branched torus cover.
