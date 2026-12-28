# PC-15008 · How large can the set of exceptional targets be?

Use the notation of the [main proof](proof.md), in particular $`M_n=\rho_\lambda(g_1\cdots g_n)`$. Define a target to be exceptional for the path if some $`M_n`$ has it as a critical value, or the convergence

```math
12n^{-3}[M_n=h]\ \longrightarrow\ T^3
```

fails there. Counting critical values as exceptional only enlarges the set requiring an estimate.

**Theorem.** For almost every path this set has real Hausdorff dimension at most **four** in the six-real-dimensional group. Moreover for any fixed pair of generalized circles $`C,C'`$ in the sphere, for almost every path the exceptional set inside

```math
\mathcal G(C,C')=\{h:h(C)=C'\}
```

has dimension at most **two** in that three-real-dimensional manifold. In particular one obtains equidistribution for almost every real projective transformation, with the same normalization. The path null set in the circle assertion may depend on the two circles.

A Haar-null set in the complex group might contain the entire real group. The second conclusion therefore needs a separate argument. We will also allow target measures chosen **after** fixing a good path.

## 1. Two available constraints

Write $`d=2`$ for the sphere case and $`d=1`$ for the circle case. In the former let $`C=C'`$ be the entire sphere and use the whole projective group. Give each line space smooth positive probability density, area in the first case and arclength in the second. Write $`v=(v_1,v_2)`$ and $`w=(w_1,w_2)`$ for the input and output pairs. On a full set of paths the main proof through its penultimate limit gives, for almost every $`(v,w)`$ under these four independent laws,

```math
D_{2,n}=n^{-2}[M_n v_1=w_1,\ M_n v_2=w_2],
 \qquad R_n D_{2,n}\ \longrightarrow\ \chi T^2/12 ,
 \tag{A}
```

with bounded local mass of $`D_{2,n}`$, where $`R_n=n^{-1}\log\|M_n\|_{\rm HS}`$ on determinant-one lifts.

Here are details for using the main proof with circle laws.

* The critical values of a holomorphic map to a complex manifold of dimension $`b`$ are covered by countably many complex submanifold patches of dimension at most $`b-1`$. Indeed decompose the critical analytic set into smooth patches, on each taking its open maximal-rank part and continuing on lower-dimensional analytic remainders, then use constant rank. A complex submanifold of codimension $`j`$ meets a smooth maximally totally real submanifold in real dimension at most $`b-j`$. The complex defining differentials have real rank at least $`j`$ on that tangent space since it spans the complex tangent space over $`\mathbb C`$. Use the real implicit function theorem on independent components. Thus successive regular-value choices of output lines still have full measure, including for the countably many subwords and auxiliary incidences. The same argument for $`M_n`$ itself bounds critical values in the group by $`2d`$, since in the circle case the group under consideration is a translate on both sides of the real projective group, a maximally totally real manifold.
* The small-ball probability of a line about an **arbitrary complex center** is bounded by a constant times radius to the power $`d`$. In the deep-tail argument of Section 2.3 of the main proof, use this bound after applying the inverse projective map to the ball. On the linear word-length event its Lipschitz constant is at most exponential in $`n`$ by the two singular values. Thus the deep tail is at most $`C\exp(C'n-dnx)`$, sufficient for every truncation there. In the unsplit use, and in (18), use the same power bound with no exponential prefactor, for the input about the orthogonal line and for the output about the image line.
* The fixed-line estimates (2) and (3) of the main proof are unchanged. All other uses of generic endpoints up through (A) are by independence, these tail estimates and Fubini. In particular the Poisson argument for the $`FG`$ term is on the **ambient product of projective lines** in parameter-space pullback, regardless of the law of the initial lines. It requires no absolute continuity of that law on the sphere.

## 2. Projection onto two line images

Work in a compact coordinate region $`K`$ of the target manifold and write $`d_K`$ for a smooth metric distance there. Let $`\nu`$ be any probability supported in $`K`$ with finite $`s`$-energy,

```math
I_s(\nu)=\iint d_K(h,k)^{-s}\,d\nu(h)d\nu(k)<\infty,\qquad s>2d .
```

Define $`\pi_v(h)=(hv_1,hv_2)`$. For almost every separated input pair $`v`$, the pushforward $`(\pi_v)_*\nu`$ is absolutely continuous in the two output coordinates. Moreover its conditional target probabilities on almost all fibers have finite $`(s-2d)`$-energy.

To see this, take the input pair under its product law restricted to a fixed positive separation $`\sigma`$. Constants can depend on $`K,\sigma`$. Uniformly for distinct $`h,k`$,

```math
\Pr_v\{\operatorname{dist}(\pi_v(h),\pi_v(k))<r\}
 \le C\left(\frac{r}{d_K(h,k)}\right)^{2d}.
 \tag{B}
```

In fact, for projective matrices $`H,L`$ representing $`h,k`$ with normalized Hilbert–Schmidt norm, the binary quadratic $`b(z)=\det(Hz,Lz)`$ on unit vectors has coefficient norm comparable to $`d_K(h,k)`$. The map from $`L`$ to this polynomial has kernel exactly the line of $`H`$, since $`LH^{-1}`$ then fixes every line projectively or is zero. Its nonzero singular values are bounded below on compact sets of invertible normalized matrices. Projective chordal and local smooth distances are comparable on $`K`$. Equivalently one may use the projective chordal distance of the matrices throughout.

After division by its coefficient norm, the absolute value of this quadratic is comparable to the product of the two chordal distances to its roots, counting multiplicity. This follows by factoring into two normalized linear forms and using compactness of the pairs of forms. The event in (B) forces these products at both input lines to be at most $`C r/d_K(h,k)`$. When this ratio is sufficiently small each line must be close to a different root by separation, first within the square root of the bound. The other root then stays a fixed distance away, improving each distance to $`O_\sigma(r/d_K(h,k))`$. This proves (B) by the two ball estimates. The remaining ratios are covered by increasing the constant. This argument is uniform even near double fixed points.

Here is a disintegration proof to make the strength of (B) precise. In bounded output coordinate patches of real dimension $`2d`$ use dyadic cubes $`Q`$ of side $`r`$ and define a measure, constant for $`w`$ in each cube,

```math
\nu_{v,r,w}=\frac{\mathbf1_{\pi_v^{-1}Q}\nu}{|Q|}.
```

Work with restrictions to compact parts of the patches, covering by countably many such parts, so the coordinate distance estimate is uniform. Write $`\alpha=s-2d>0`$. Integrating over $`w`$ and $`v`$ gives

```math
\iint I_\alpha(\nu_{v,r,w})\,dw\,dv
 \le C r^{-2d}\iint d_K(h,k)^{-\alpha}
 \Pr_v\{\operatorname{dist}(\pi_v(h),\pi_v(k))\le C'r\}\,d\nu(h)d\nu(k)
 \le C'' I_s(\nu).
```

This also bounds the integral of the squared masses by compactness of $`K`$. By Fatou, for almost every $`v`$ the dyadic densities of the projected measure have bounded $`L^2`$ norm along a subsequence. Their weak measure limit is that projection, proving absolute continuity. For fixed such $`v`$ differentiate the projected measures obtained by weighting $`\nu`$ by a countable dense subset of $`C(K)`$, including constants. Dyadic differentiation gives weak convergence for almost every $`w`$ to the conditional measure times the projection density. Use lower semicontinuity of energy (truncate the kernel) and Fatou again to obtain finite energy where the density is positive, almost everywhere. One can take a disjoint Borel partition of the output space into pieces contained in compact subcharts and restrict in this argument by the output piece. Finally exhaust distinct inputs by positive separations.

## 3. The remaining scalar equation

Fix a path satisfying Section 1. For any $`\nu`$ as above, choose a pair of distinct inputs $`v`$ for which the projection conclusion holds and (A) holds for almost every output. Almost every fiber for the projected probability then has (A) and a conditional probability $`\nu_w`$ of finite $`\alpha`$-energy. Fix such a fiber with distinct outputs. For every ball of radius $`r`$ its conditional mass is bounded by

```math
\nu_w(B)\le (2r)^{\alpha/2} I_\alpha(\nu_w)^{1/2},
```

by restricting both variables to the ball.

Choose an independent third input $`v_3`$ from a small arc or disk a positive distance from both inputs. On this fiber $`h\mapsto hv_3`$ has uniformly Lipschitz inverse on its image in $`K`$, by the smooth inverse of evaluation on three distinct lines. The output triples stay compactly separated for the indicated input choices. Thus the conditional law of $`hv_3`$ for fixed $`v_3`$ has the same ball bound up to a constant, including for arbitrary centers by enlarging the radius.

For

```math
u_n=n^{-1}\log|\det(M_n v_3,hv_3)|
```

use unit representatives for both lines in the determinant. At any parameter $`R_n-u_n`$ is nonnegative. Its multiple by $`n`$ has a uniform exponential tail over $`v_3,h`$ on this fiber, by first estimating the input component in the top singular direction and then estimating the conditional chordal distance of the output from $`M_n v_3`$. The Hilbert–Schmidt versus operator norm costs at most a fixed additive constant in this unnormalized estimate. Constants may depend on the fiber. As in (18) of the main proof, integrate against the locally bounded trace masses of $`D_{2,n}`$, which are fixed before the third equation. Jensen for the exponential against the normalized trace and summability show that locally almost surely

```math
\|(u_n-R_n)D_{2,n}\|\longrightarrow0 .
```

No summability in the fiber variable is required. For regular targets the two-incidence manifold is transverse to the final equation at all its zeros, by the triple identification. Critical targets have $`\nu`$-measure zero by the dimension bound above and finite $`s`$-energy. Therefore on the fiber, almost surely,

```math
n^{-3}[M_n=h]=dd^c(u_nD_{2,n})\longrightarrow T^3/12
```

by (A). The conclusion depends only on $`h`$. Disintegrating proves it for $`\nu`$-almost every target.

## 4. Concluding the dimension estimate

The exceptional set for a fixed path is Borel. The critical-value sets are countable unions of compact images by exhaustion. On regular values each compactly supported smooth test pairing is continuous locally by submersion charts on the compact support. A countable dense collection of tests suffices, including local mass cutoffs by positivity.

If that set had dimension greater than $`2d`$, on some compact coordinate region it would support a probability of finite $`s`$-energy for some $`s>2d`$. Indeed apply [Frostman's lemma for Borel sets, Theorem 2.12](https://oulurepo.oulu.fi/bitstream/handle/10024/16353/nbnfioulu-202006172456.pdf?isAllowed=y&sequence=1#page=10) at an intermediate exponent strictly above $`s`$ and sum over dyadic annuli. This contradicts Section 3. Crucially the path was fixed before choosing the measure. This proves both bounds.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
