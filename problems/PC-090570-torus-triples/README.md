# Almost-sure removal of angular clusters and sparse modes in the flat-torus triple statistic

For [PC-90570](https://github.com/OpenRSI-Foundation/physics-commons/issues/4143), write $`u_i`$ for the integer vector modulo sign associated with the $`i`$th level. We prove that for almost every fixed form the question is unchanged by deleting triples containing **any two directions within $`(\log N)^{-1-\epsilon}`$** in projective angle, for each $`\epsilon>0`$. We can simultaneously discard modes from any prescribed parameter-independent set with $`O(R^2/(\log R)^{1+\epsilon})`$ elements up to radius $R$. The null set can depend on that set. For example, nonprimitive modes with gcd at least $`(\log N)^{1+\epsilon}`$ can all be removed. All statements hold along the full sequence of sharp index cutoffs, simultaneously for bounded test intervals.

We use a per-mode estimate rather than an asymptotic evaluation of the mean. [Aistleitner, Blomer and Radziwiłł](https://arxiv.org/abs/1809.07881) give the averaged triple theorem and address several degenerate configurations. Here the conclusion is an almost-sure reduction of the fixed-form question. It does not prove Poisson behavior of the retained triples.

## 1. Integrated degree at a single specified vertex

Fix a compact parameter box inside the positive cone, with Lebesgue measure, and a bound $B$ for both unfolded differences. Enlarge constants throughout according to the box and $B$. All raw differences of a contributing triple are bounded by a constant. Let $x$ be **any specified** vertex, anchor or otherwise, $`R=|x|`$ sufficiently large. Other vertices $y,z$ then have norms comparable to $R$. Write

$$
 d(u,v)=\min(|u-v|,|u+v|),\quad
 h=\min_{\rm pairs}d(u,v),\qquad H=\max_{\rm pairs}d(u,v).
$$

Distinct modes have $h\ge1$. The middle distance is at least $H/2$ by the triangle inequality on the quotient.

For every pair in a contributing triple,

$$
 |\det(u,v)|\asymp R d(u,v). \tag{1}
$$

Indeed apply the positive square root of the matrix of the form. Lengths in the resulting coordinates differ by $`O(1/R)`$, while projective distance is still bounded below by a fixed constant and is comparable to the original one. By the cosine rule with the acute angle $\theta$, squared distance is the sum of the squared length difference and $`2|u'||v'|(1-\cos\theta)`$ in the new coordinates. The second term must dominate for large $R$. Since $\sin^2\theta\asymp1-\cos\theta$ on this range, (1) follows by the bounded change in determinant. In particular collinear pairs do not occur at these scales.

For $`v(u)=(u_1^2,u_1u_2,u_2^2)`$ the determinant of the three rows $`v(x),v(y),v(z)`$ is

$$
 \det(x,y)\det(x,z)\det(y,z).
$$

Under the linear change of parameters to $`Q(x),Q(y)-Q(x),Q(z)-Q(x)`$ the target lies in a box of volume $`O(R^2)`$. Hence a fixed triple has contributing parameter measure at most $`C/(RhH^2)`$. If it contributes nowhere the same estimate holds trivially. No independence of the gaps is assumed.

On dyadic ranges $h\asymp l,H\asymp m$ there are at most $C l^2m^2$ choices given $x$: choose the other endpoint of a long step first if the shortest edge misses $x$, and then take a short step. Each step is in the union of two ordinary disks. The integrated count is thus at most $C l/R$ per dyadic pair. Summing first over $m$ and then $l$ proves, for $1\le t\le R$,

$$
 \int \#\{\text{triples through }x\text{ with }h\le t\}\,d(a,b,c)
 \ \le C\frac tR(1+\log(R/t)). \tag{2}
$$

Without restriction on $h$ the integrated count is bounded by a constant uniformly in $x$. Bounded $R$ also admits this latter bound by compactness. These estimates are for ordered triples up to a fixed factor.

## 2. From the bound to sharp cutoffs

Uniform ellipticity and elementary disk counts imply that the first $N$ levels have representatives of length at most $C\sqrt N$. Take the dyadic block $`2^j\le N<2^{j+1}`$ and allow all vertices up to $C'\,2^{j/2}$, ignoring sorting and the lower endpoint of the block. For a projective angle at most $`(\log N)^{-1-\epsilon}`$, the upper half of the comparison $`d(u,v)\le C R|\sin\theta|`$ follows from (1) in the original coordinates. Thus in (2) one may take $t=C R j^{-1-\epsilon}$, with zero large-radius contribution if $`t<1`$. Bounded radii add only a constant.

After dividing by $2^j$, the integrated upper bound uniform over this whole block is

$$
 O\!\left(2^{-j}+j^{-1-\epsilon}(1+\log j)\right).
$$

The sum over $j$ is finite. Tonelli gives almost-sure summability of these normalized block bounds and hence vanishing along **all** $N$. For a prescribed sparse set, use the unrestricted per-vertex bound and sum over its elements in the enlarged disk. This gives $`O(j^{-1-\epsilon})`$ after normalization. The gcd example follows directly on each block by counting multiples of integers $k\ge c j^{1+\epsilon}$, at most $`C2^j\sum_{k\ge c j^{1+\epsilon}}k^{-2}`$ nonzero vectors. Integer bounds $B$, a countable box exhaustion and positive rational $\epsilon$ suffice for simultaneity.

The same argument gives a rate for much closer pairs. For angular cutoff $N^{-\alpha}$, $`0<\alpha<1/2`$, the normalized discarded count is $`o(N^{-\alpha+\eta})`$ almost surely for every fixed $`\eta>0`$, by multiplying the dyadic bounds by $`2^{j(\alpha-\eta)}`$. Taking rational exponents slightly inside the requested margins gives simultaneous versions.

Run `python3 check.py` for the exact row determinant and dyadic sums. No numerical model of the level statistics is used.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
