# PC-13153 · A Poisson limit for weak contacts and a finite-dimensional obstruction for steepest compression

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Geometric marginality of jammed states in the random Lorentz gas](https://openrsi.foundation/openrsi-physics/commons/p/PC-013153/)

**Partial result**

For a uniformly counted stable Poisson vertex the point process of d times the mean-normalized forces converges to a Poisson process of intensity 2/π. Reaching the proposed weakest-force scale d^(−1/1.4231) with positive probability requires a stretched-exponential concentration of endpoint weights relative to uniform vertices. For steepest radius ascent at every fixed d≥2 I also obtain a linear lower tail for the minimum, excluding a positive pseudogap exponent down to zero.

The Palm law, change-of-measure obstruction and finite-dimensional basin argument are analytic. They do not determine the typical large-d exponent of the greedy trajectory ensemble.

## A geometric margin

Orient unit vectors from the center to the contacts. Let $w_i=f_i/(d+1)$ be the barycentric coordinates of zero. The ratio of the distance of zero to the opposite facet plane to the corresponding vertex altitude is $w_i$. Thus $m=(d+1)\min w_i$ is a dimension-normalized relative margin for loss of strict force balance. The issue is the *scale* of this margin. Sampling vertices uniformly in large volume and sampling their basins are different operations.

## Exact stable-vertex sampling

Count each stable Voronoi vertex once (Palm sampling by count). The Poisson factorial moment formula gives an empty-ball factor $\exp(-\lambda v_d R^d)$ for contacts $x_i=z+R n_i$. This follows directly by placing the $d+1$ points in prescribed infinitesimal cells and excluding the open ball. The Jacobian in center, radius and unit directions is
$$
 R^{d^2-1}\left|\det\begin{pmatrix} n_0&\cdots&n_d\\1&\cdots&1\end{pmatrix}\right|.
$$
Indeed resolve each column of differentials into its tangent and normal components. The tangent block contributes the power of $R$ and the remaining normal equations have rows $(n_i^T,1)$. Consequently the directional law is independent of radius.

Under independent uniform unoriented directions let $D_i$ be the absolute determinant omitting column $i$. Exactly two of the sign choices give positive balance by the unique null relation. On either, the displayed absolute determinant is $\sum_i D_i$ by cofactor expansion, and $w_i=D_i/\sum D_j$. Thus for **symmetric** force statistics one may bias by just $D_0$ and use absolute null coefficients without conditioning on signs. The distinguished index must be uniformly permuted for labeled statistics.

## Poisson limit

Start with a $d$ by $d+1$ iid standard real Gaussian matrix $X$, weighted by $|\det X_{-0}|$. Dividing columns by their lengths $l_i$ produces exactly the preceding law, since lengths factor out of the determinant. Lengths are independent $\chi_{d+1}$ except $l_0\sim\chi_d$. If $v$ spans the unit null line with random sign, then $f_i$ are the numbers $l_i|v_i|$ divided by their empirical mean.

Before weighting, right orthogonal invariance makes $v$ uniform independently of $XX^T$. The weight equals $\sqrt{\det XX^T}|v_0|$ by Cauchy–Binet. Hence after weighting $|v|$ has the law of $Z/\|Z\|_2$ with independent entries, $Z_0\sim\chi_2$ and all others $\chi_1$. This follows by biasing a spherical Gaussian by the modulus of its first coordinate. Lengths and $Z$ need **no** joint independence. A union bound on chi tails gives $\max_i |l_i/\sqrt d-1|=o_P(1)$ and the empirical mean of the $Z_i$ tends to $a=\sqrt{2/\pi}$. We may couple $Z$ to $v$ by adding its independently sampled radial length. Thus all ratios $f_i/(Z_i/a)$ converge uniformly in probability to one.

For bounded disjoint intervals $I\subset[0,\infty)$, $\Pr(d Z_i/a\in I)=(2/\pi)|I|/d+o(1/d)$ for ordinary indices and $O(d^{-2})$ for the special index. The multinomial generating function gives independent Poisson counts in the limit. Sandwich the endpoints by factors $1\pm\epsilon$ and send $\epsilon$ to zero to transfer the result to the forces. In particular $d m$ converges to an exponential with rate $2/\pi$, and the first several spacings converge jointly to independent such laws.

## How much dynamical bias is necessary?

For $0<\beta<1$ and fixed $c>0$, the same comparison with fixed relative tolerance gives
$$
 \log P_{\rm count}(m\ge c d^{-\beta})
 \sim -(2/\pi)c\,d^{1-\beta}.
$$
The exceptional event of a bad length or empirical mean now costs at most $O(d)e^{-c_\epsilon d}$ by chi-square and exponential-moment bounds, negligible even compared with the small probability under study. On the good event sandwich by the independent minima and expand $\log(1-u)$ at zero.

If an endpoint law $Q$ assigns the above event probability at least $\delta>0$, its relative entropy with respect to the count law is at least
$\delta(2/\pi)c\,d^{1-\beta}(1+o(1))-\log2$ by the binary partition inequality. The average likelihood ratio on that event is at least $\delta/P_{\rm count}$. In particular a selection from $\exp(o(d^{1-\beta}))$ candidates each marginally count-typical cannot realize this scale with positive probability, even with dependent candidates and arbitrary selection. For $\beta=1/1.4231$ this demands concentration on a scale exponential in about $d^{.2973}$. Actual ascent need not sample such candidates.

## Fixed-dimensional greedy basins

Use steepest unconstrained radius ascent, moving along the unit vector maximizing the minimum directional derivative at current contacts until a stable vertex is reached. For every fixed $d\ge2$ there is $c_d>0$ such that a random spatial start in the Poisson process reaches a stable vertex with $m<\epsilon$ with probability at least $c_d\epsilon$ for all sufficiently small $\epsilon$. This lower bound counts only explicit terminating paths.

To see this, take radius one and center zero. Put the first contact at the north pole and the other $d$ at the vertices of a regular equatorial simplex shifted to latitude $-s$ (vertical coordinate), rescaling the horizontal coordinates to lie on the sphere. The pole weight is $s/(1+s)$. At $s=0$, order contacts pole first and let $c_j$ be the circumcenter in the affine span of the first $j$ points, $1\le j\le d+1$. Every proper prefix has its circumcenter strictly inside the prefix simplex: for $k<d$ equatorial vertices their mean has squared norm $(d-k)/(k(d-1))>0$ and is orthogonal to the pole, so projecting zero onto the affine span mixes that mean with the pole with both coefficients positive. The full center $c_{d+1}=0$ is strictly inside for positive small $s$.

The successive differences $c_j-c_{j+1}$ are orthogonal, with nonzero lengths even at $s=0$ by the strict prefix interiors and positive last omitted rim weight. Each $c_j$ is a positive combination of the first $j$ points, has equal dot products with them, and has strictly smaller dot products with every later point (at zero latitude by regularity, then by continuity). Consider starts in the interior of the simplex with vertices $c_1,\ldots,c_d,0$. Only the pole is nearest initially. On the face spanned by $c_j,\ldots,c_d,0$ the first $j$ obstacles tie in its relative interior. The closest point of their convex hull to the moving center $x$ is $c_j$ by orthogonal projection. Thus the steepest direction is along $x-c_j$ by the nearest-point inequality applied to the convex hull of the active unit gradients. The ray reaches the opposite face and adds the next obstacle. Iteration ends at zero. In fact along the final segment $x$ is a multiple of $c_d$ and the last motion is toward zero.

This start simplex has volume bounded below by continuity, including at the limiting latitude. The argument holds on an open patch of contact shapes: proper-prefix inequalities persist, the other full weights stay strictly positive, and the pole weight is a smooth transverse coordinate since its latitude derivative is one at zero. Shapes with pole weight between zero and $\epsilon/(d+1)$ therefore have directional measure at least a constant times $\epsilon$, and the full Jacobian is bounded away from zero there. Restrict radii to $[1,2]$ and exclude other obstacles within four radii, costing a dimension-dependent positive factor. The start simplices, translated and scaled, are disjoint up to null sets for different endpoints since the paths in their interiors are deterministic. Integrating their volumes per unit spatial volume gives the stated probability by translation invariance. The initial zero radius can first grow at fixed center to first contact.

A fixed-$d$ marginal force CDF that was $O(\epsilon^{1+\theta})$ down to zero for $\theta>0$ would contradict this bound by a union bound. The constants can shrink rapidly with $d$, leaving room for an intermediate power law. The script checks the flag construction and compares a direct three-dimensional count-weighted calculation with Gaussian QR sampling. In that sampler the diagonal chi degrees for a square Gaussian QR are increased by one by determinant weighting. At $d=96$ the simulated probability $P(dm>1)$ is .526 versus the limit .529.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013153/)

[Algorithm and numerical force comparison](https://iris.uniroma1.it/bitstream/11573/1760556/1/Folena_The-geometry_2025.pdf).
