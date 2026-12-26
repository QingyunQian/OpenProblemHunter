# How to compare infinite-time occupations without assuming ergodicity

The classical ensemble keeps evolving after the last sample in the [time series](tables/timeline.csv). Substituting the last window for its infinite-time average could bias the comparison. Here is a lower bound that uses only **finite** segments, together with numerical estimates of the terms that occur in the bound. Its derivation is independent of the map and the implementation. See [the reductions](tables/limits.csv), [sampling code](limit.cpp) and [estimator](limit.py).

## A finite-segment inequality

Work with an invertible probability-preserving map $`F`$, normalized phase volume $`\mu`$, probability density $`\rho`$ bounded on phase space and exterior indicator $`f`$. Let $`P`$ denote conditional expectation onto invariant functions. By the mean ergodic theorem, the infinite Cesàro mean starting from $`\rho`$ is

```math
C_\infty=\int \rho P f\,d\mu=\int (P\rho)(P f)\,d\mu.
```

One can also see the theorem here by decomposing $`L^2`$ into fixed vectors of the Koopman unitary and the closed span of differences $`h-h\circ F`$. Averages telescope on the differences and are uniformly contractive.

Let $`0\le g\le\rho`$. Use the averages

```math
a(z)=\frac1T\sum_{i=0}^{T-1}g(F^iz),\qquad
 b(z)=\frac1T\sum_{i=0}^{T-1}f(F^iz).
```

Take $`0<c<1`$ and $`s>0`$. The following **concave** minorant of the product is useful even for sharply peaked initial densities,

```math
L(a,b)=\min\left(ca,\ \inf_{0<v\le c}\{va+s^2(b/v-1)\}\right).
```

Indeed it is an infimum of affine functions. When $`b\ge c`$, use the first term to see $`L\le ab`$. When $`b<c`$, use $`v=b`$, or the limit $`v\downarrow0`$ for $`b=0`$. Since $`Pa=Pg`$ and $`Pb=Pf`$, conditional Jensen gives

```math
C_\infty\ge\int (Pa)(Pb)\,d\mu\ge\int L(Pa,Pb)\,d\mu
 \ge\int L(a,b)\,d\mu. \tag{1}
```

This avoids a time-to-equilibrium assumption. It matters that a concave function is applied **before** averaging over segments. Simply averaging $`ab`$ need not give a lower bound.

Set $`G(a,b)=[L(a,b)-L(0,b)]/a`$ for $`a>0`$. Put $`G(0,b)=c`$. Since each affine slope in $`a`$ lies in $`[0,c]`$, $`0\le G\le c`$, and by concavity $`G`$ is nonincreasing in $`a`$. Explicitly $`L(0,b)=-s^2(1-b/c)_+`$, and

```math
G(a,b)=
 \begin{cases}
 c & ac^2\le s^2 b,\\
 \min\{c,[2s\sqrt{ab}-s^2+s^2(1-b/c)_+]/a\}& ac^2>s^2 b.
 \end{cases}
```

The formula follows by minimizing over $`v`$. Any harmless choice at $`a=0`$ gives the same integral of $`aG`$.

Write $`b_D`$ for the exterior average over just $`D`$ iterates, with $`D\mid T`$. For any pointwise upper estimate $`a^+\ge a`$,

```math
\boxed{\quad C_\infty\ \ge\
 \int g(z)\,\frac1T\sum_{j=0}^{T-1}G\big(a^+(F^{-j}z),b(F^{-j}z)\big)\,d\mu(z)
 -s^2\int (1-b_D(z)/c)_+\,d\mu(z).\quad} \tag{2}
```

To prove this, write the gain in (1) as $`\int aG`$, replace $`G(a,b)`$ by $`G(a^+,b)`$, expand $`a`$ and change variables separately for each summand. For the cost, $`b`$ is a mean of $`T/D`$ block averages. The positive part is convex. Each block separately has the same integral by invariance. The use of $`D<T`$ can only make this lower estimate more conservative.

## Sampling the two terms

In centered coordinates write

```math
u=x+y,\quad v=x-y,\quad m=p_1+p_2+v/20,\quad n=p_1-p_2+u/20.
```

These variables here absorb the $`\sqrt2`$ of the rotated coordinates. Use $`B=.9`$, $`A=\sqrt{10}/B`$ and

```math
d(z)=\pi[(u/A)^2+(v/B)^2+A^2m^2+B^2n^2].
```

The normalized covering density at inverse Planck constant $`N`$ is $`g_N(z)=4N^2e^{-Nd(z)}`$. Retain just the copy in the central half-open unit cube. The discarded images are nonnegative, so this choice for $`g`$ is valid for the wrapped density. This restriction is only in the lower-bound calculation.

Draw a covering point $`z`$ from the equal mixture of $`g_{42}`$ and $`g_{126}`$. Set the contribution to zero outside the cube. Inside the cube use the weight

```math
R_N(z)=\frac{2(N/42)^2e^{-(N-42)d(z)}}{1+9e^{-84d(z)}}.
```

At all six studied $`N`$ this lies in $`[0,2]`$. To check it, put $`q=N-42`$. Maximizing $`y^{q/84}/(1+9y)`$ over $`y\ge 0`$ shows that it suffices to have

```math
N^{168}q^q(84-q)^{84-q}\le 42^{168}9^q84^{84}
```

with $`0^0=1`$. The code checks this by integer arithmetic, including the endpoints. Choose $`j`$ uniformly in $`0,\ldots,T-1`$, independently of $`z`$. Compute $`G`$ on the segment from $`-j`$ through $`T-1-j`$ by starting two trajectories at $`z`$ and iterating in opposite directions. Weight by $`R_N`$ to estimate the gain. This gives one observation in $`[0,2c]`$ per segment. The cost uses separate uniform initial conditions and observations in $`[0,s^2]`$.

For multiple horizons, one uniform fraction $`U`$ determines $`j=\lfloor UT\rfloor`$. Both parts of the interval are nested as $`T`$ increases. Reuse across $`T`$ or $`N`$ is fine. Never count points **within** a segment as independent observations.

## The classical numerical model and its errors

The principal computation uses $`w=48`$, $`Q=2^w`$ subdivisions per coordinate. Label a cell by its lower corner $`i/Q`$, with signed integer $`-Q/2\le i<Q/2`$. Define a map on the entire torus by transporting each cell by an integer translation in these units, preserving the intra-cell position. The drift adds or subtracts momentum labels. The kick adds the nearest integer to $`Q`$ times the increment calculated at the resulting position label. Both transformations are shears, so even a rounded kick lookup defines a permutation. Each realizes a volume-preserving bijection, with an exact inverse using the same lookup. The implementation uses integer wrap and reverses the two operations in reverse order. It checks many forward-backward identities. With threshold boundaries on cell edges, $`f`$ is constant almost everywhere in a cell. At the positive threshold the cell counts as exterior, at the negative threshold it counts as interior. The boundary points themselves have zero volume.

For a node $`z_0`$ and another point $`z`$ in that cell,

```math
|d(z)-d(z_0)|\le
 \pi[4(A^{-2}+B^{-2})+2(1.05)(2.1)(A^2+B^2)]/Q <64\pi/Q.
```

Indeed $`|u|,|v|\le1`$, $`|m|,|n|\le1.05`$, with changes at most $`2/Q`$ and $`2.1/Q`$ respectively. Thus for a given segment compute the upper estimate of $`a`$ using $`4N^2e^{64\pi N/Q}`$ times the mean of $`e^{-Nd(z_0)}`$. When $`42d>55`$ the omitted summand is below $`e^{-55}`$ for every $`N`$ here. The code adds $`e^{-54}`$ to the mean and multiplies the retained sum by $`1+10^{-7}`$ as numerical slack. In exact arithmetic the bound follows already with $`e^{-55}`$ and factor one. This calculation never needs to interpolate individual trajectories inside a cell.

The $`w=35`$ replication uses exactly the same prescription. The third calculation, marked `bits=0`, runs the direct forward and inverse double-precision formulas of the smooth map without imposing this grid, omitting the intra-cell correction. In that calculation the change of variables in (2) refers to the ideal smooth map, and floating-point segments are its numerical approximation.

Two limitations deserve emphasis.

* The grid maps are exactly reversible at any horizon. This removes a long-time forward/backward mismatch **within the discretization**. For any fixed horizon, in the ideal arithmetic scheme the mesh refinement converges in (2). The one-step maps and inverses converge uniformly in torus distance, and the finitely many preimages of detector and chart boundaries have measure zero, so bounded convergence applies to the segment integrals. There is no useful uniform error estimate from this argument at the very long horizons studied here. We do not deduce convergence of the invariant decompositions of the grid maps.
* Confidence limits cover sampling under ideal independent draws and accurate evaluation of the two integrals. They exclude systematic error from the discretization, finite random-number generator, and numerical functions. The continuous-map inference is a computational prediction. The proof of (2) for the continuous map and the [quantum enclosures](spectrum.md) have separate logical status.

## Protocol

Exploratory calculations at $`N=126`$ included a simpler clipped-density bound, then the concave bound with tuning of $`c,s`$. For the reported analysis I fixed the following choices before collecting a new sample. The two $`k`$ values use separate streams throughout this test.

| calculation | packet segments | uniform segments | largest $`T`$ |
|---|---:|---:|---:|
| 48 bits | 8192 | 131072 | $`2^{24}`$ |
| 35 bits | 4096 | 65536 | $`2^{22}`$ |
| direct floating point | 4096 | 65536 | $`2^{22}`$ |

All use $`D=2^{15}`$. At $`T=2^{17},2^{19},2^{21}`$ use $`(c,s)=(.16,.64)`$. At $`2^{22},2^{24}`$ use $`(.19,.68)`$. Apply the bounded-variable binary relative entropy intervals described in [the main answer](proof.md) after rescaling the gain and the cost to the unit interval. Use a separate family of at most 1024 means and total error probability .005. There are 156 rows, each requiring at most two intervals. Subtract the upper endpoint for the cost from the lower endpoint for the gain. The column `point` estimates the **lower bound** in (2), `lower` is its statistical lower endpoint and `margin` subtracts the upper endpoint of the certified closed quantum mean. None of these estimates purports to locate $`C_\infty`$ exactly.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
