# PC-8859 | Weak illumination on arbitrary branched translation covers of Veech surfaces

We prove the requested density-one convergence for **every connected finite branched translation cover of any Veech surface**, with no restriction on the branch locus. This includes a continuum of non-lattice examples which are not torus covers. More generally the theorem holds throughout each finite translation commensurability class containing a surface with almost-every-pair directional disjointness.

There is a uniform strengthening. Let $\sigma$ denote normalized angular measure and $\mu$ normalized area. For $f$ continuous with zero area integral,

$$
 \lim_{T\to\infty}\ \sup_{p(\cdot),\ \|w\|_{L^2(\sigma)}\le 1}
 \frac1T\int_0^T\left|\int w(\theta) f(F_\theta^t p(\theta))\,d\sigma(\theta)\right|^2 dt=0 .
$$

Here the launch point may depend measurably on angle, provided almost every forward ray avoids cone points. Both launch rule and weight can vary with $T$. The statement gives the problem's conclusion at every regular point on these surfaces. We leave general translation surfaces open.

## Inputs and scope

[Chaika and Hubert](https://arxiv.org/pdf/1510.05955) use directional disjointness for weak illumination and prove the typical-surface result. We use the Veech-surface pair theorem of [Chaika, Appendix A to Burrin and Fairchild](https://arxiv.org/pdf/2211.14621), including Remark A.14, which also discusses torus covers. The input on a fixed surface is the [Kerckhoff–Masur–Smillie theorem, reviewed in Hubert and Schmidt](https://math.uchicago.edu/~masur/hs.pdf) that almost every directional flow is uniquely ergodic. We transfer disjointness across arbitrary finite branched covers by simultaneous projection and a fiber product of eigenfunctions. The uniform statement then follows by controlling the entire two-angle kernel.

## 1. Transfer in both directions

A translation covering is a local translation off finitely many branch values and their preimages. Fix the length scale on cover and base to agree until the end. Removing orbits meeting marked points costs zero area in each direction. Thus each pair of directions gives two finite extensions of the respective measure-preserving flows. Area disintegrates uniformly over almost every fiber. Work with directions for which both upstairs and downstairs flows are ergodic, a full-measure restriction for each fixed pair of surfaces.

Suppose the two base flows are disjoint, so the sole invariant coupling with the given marginals is their product. The upstairs flows have **no common nonzero frequency**. In fact an upstairs eigenfunction at frequency $\xi$ has constant nonzero modulus by ergodicity, and multiplying its values over all $d$ sheets gives a measurable nonvanishing downstairs eigenfunction at frequency $d\xi$. Flow transport just permutes the sheets. The same degree occurs for the two directions. A common nonzero frequency downstairs contradicts disjointness, since the product would have a nonconstant invariant function and would split into invariant couplings by ergodicity of the marginals.

Consequently the upstairs product is ergodic. For clarity, a nonconstant invariant function on the product, after subtracting its mean, has zero conditional means. As a Hilbert–Schmidt kernel it gives a nonzero compact intertwiner between the two mean-zero Koopman spaces. A positive eigenvalue of its modulus yields a finite-dimensional invariant subspace mapped injectively to the other side. Simultaneous diagonalization supplies a common frequency, necessarily nonzero.

Any upstairs joining projects to the product below, so is absolutely continuous with respect to the upstairs product, with density at most $d^2$. This follows by disintegrating over pairs downstairs, where the product gives each of $d^2$ points mass $1/d^2$. Ergodicity therefore forces product measure. Conversely, a downstairs joining lifts using independent uniform fiber choices, giving descent of disjointness. Iteration proves the stated transfer, with the almost-every-pair quantifier for each fixed surface. A common rescaling of the two flows does not change disjointness.

## 2. Uniform empirical measures at a fixed good pair of angles

Fix a uniquely ergodic direction with no saddle connection. The latter excludes just countably many directions. The empirical measures of arbitrarily chosen nonsingular forward segments of lengths tending to infinity converge to area, even with varying starting points. Here is a justification taking account of the discontinuities of the flow.

Take a weak subsequential limit. Every fixed straight segment parallel to the direction and terminating at a singularity has zero mass in the limit. Indeed, for any fixed $M$, in a sufficiently thin neighborhood of this finite segment a ray can spend only a bounded total time in any time window of length $M$, with the bound depending on the segment but independent of $M$. To see this precisely, the segment has no self-intersection or other singularity in its interior, and cannot extend to a second singularity. Any limiting ray running along it must leave at the end, possibly by one of finitely many outgoing separatrices. None of these continuations can meet the segment again or hit another singularity within finite time, by absence of saddle connections. More formally, if the bound (say segment length plus one) failed for arbitrarily small neighborhoods, take a uniformly converging subsequence of the length-$`M`$ paths by compactness and unit speed. The limit is straight at regular points and passes through any cone encounter without waiting. Indeed inside a small embedded cone disk each connected visit lasts at most its diameter by planar development, while successive visits to a half-sized disk separated by an exit from the full disk require at least the radius in travel. Hence there is at most one cone encounter, and the limit spends at most the segment length on that segment. The upper limit of the occupation times of the shrinking neighborhoods cannot exceed that time, a contradiction. The same proof applies to an outgoing segment and to an isolated cone point. Divide the original long orbit into length-$`M`$ windows, apply the open-set bound for weak convergence to one sufficiently thin neighborhood and send $M$ to infinity.

For each fixed time shift the flow is continuous outside finitely many such segments and singularities. Passing the empirical shift identity to the limit proves invariance. The exceptional complete separatrices are null by countable union, and unique ergodicity gives area. In the absence of singularities ordinary continuity suffices.

Now take a pair with these properties and disjoint flows. Every limit of joint empirical measures with arbitrary forward starts has area marginals by the preceding argument. Product-flow invariance follows from the same shift identity since the discontinuity sets have null marginals. Disjointness forces the product. This proves joint equidistribution uniformly in the two starting points by the sequential criterion.

## 3. From the pair result to the claim

For any sequence of times $T\to\infty$ and allowed launch rules, form the kernel

$$
 K_T(\theta,\phi)=\frac1T\int_0^T f(F_\theta^t p(\theta))
             \overline{f(F_\phi^t p(\phi))}\,dt.
$$

It goes to zero almost everywhere by Section 2, and hence in $`L^2(\sigma\otimes\sigma)`$ by boundedness. The displayed mean square in the theorem is bounded by $`\|K_T\|_2\|w\|_2^2`$ by Fubini and Cauchy–Schwarz. The sequence and rules were arbitrary, giving uniformity. For a constant regular launch point only countably many directions hit a singularity, by the countable path classes to the singularities and their holonomies.

Finally take a countable uniformly dense list of continuous tests and $w=1$. For each $j$ the set of times at which any of the first $j$ centered averages exceeds $1/j$ in modulus has density zero. Choose increasing cutoffs tending to infinity such that for every end time past cutoff $j$ that exceptional set occupies at most a $1/j$ fraction from zero. In the interval from cutoff $j$ to cutoff $j+1$ delete that exceptional set. Since the exceptional sets are nested, the union of all deletions still has density zero. Uniform approximation supplies one good set for all continuous functions at each point.

## 4. Explicitly outside the lattice and torus cases

Use the [regular octagon with opposite sides identified](https://arxiv.org/abs/0905.0871), in algebraic coordinates. In a regular disk cut along a short segment of slope $\xi$ for any transcendental real $\xi$, and cross-glue two copies along the cut. The result is a connected double translation cover branched at the two endpoints. The seam is a saddle connection. Every absolute period upstairs projects to an absolute period downstairs and has algebraic components before area rescaling. Thus no closed straight trajectory has slope $\xi$. By the Veech dichotomy the new surface is not Veech.

It cannot be a translation cover of a torus either. The octagon side vectors are absolute periods since its vertices are identified. With unit sides and a horizontal side these include $`(1,0),(0,1),(1/\sqrt2,1/\sqrt2)`$ up to signs. Twice each period occurs upstairs by lifting a representative avoiding the branch values twice. Their integer span is nondiscrete, whereas a torus cover has periods in a lattice. This also exhibits a continuum of similarity classes, since one surface has countably many saddle directions and the construction can be taken with a horizontal saddle and fixed absolute-period directions (up to rotation a pair of saddle directions has only countably many possible angles on one surface).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text under CC BY 4.0. Third-party materials retain their original terms.
