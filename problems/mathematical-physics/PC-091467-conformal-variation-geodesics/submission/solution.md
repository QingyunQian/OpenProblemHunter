# PC-91467 · Typical simple CLE carpet geodesics are unique by local conformal variations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is there a unique intrinsic shortest route between two typical points of a simple conformal loop carpet?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091467/)

**Full solution**

Yes for every $8/3<\kappa<4$. Almost surely the metric in the question has exactly one constant-speed geodesic for $\mu_X^{\otimes 2}$-almost every pair. I derive a length change formula on the entire closed carpet, including boundary contacts. Varying the loop by local holomorphic flows makes the length integrals of every harmonic polynomial agree across all minimizers. Replacing a single differing arc then contradicts harmonic approximation on a Jordan curve.

The measure-class argument uses the intensity of marked whole-plane loops before selecting the loop in the question. It does not require a conformal symmetry of the unit-disk selection rule or uniqueness at every deterministic pair.

## 1. Work with a marked loop before applying the selection rule

Write $\Gamma$ for the whole-plane nested ensemble. Use the measure obtained by summing over its loops $L$, retaining the non-nested ensemble immediately inside $L$, then taking expectation. Mark two points by the product of the normalized canonical measures. Call the resulting measure $\mathcal M$. We will only use its measure class. We can restrict to loops surrounding zero and lying in a given open disk centered at zero. This measure is sigma finite (one may cut off very small diameters), or one can work throughout with an equivalent probability. An almost-everywhere statement for this measure applies to the loop chosen in the question: an exceptional selected loop with a positive conditional bad-pair probability would contribute to the sum. There is no need for the selection itself to commute with a change of coordinates.

Here are the measure-class facts used below.

* By Ang–Cai–Sun–Wu, Theorem 1.1, the unmarked loop intensity is a constant times the whole-plane SLE loop measure. For a conformal bijection $f:V\to V'$ of bounded simply connected neighborhoods, the pushforward of the intensity restricted to loops compactly contained in $V$ is **equivalent** to the corresponding restriction in $V'$. Indeed, Zhan's Theorem 5.1 gives a conformally invariant unrooted subdomain measure with a strictly positive finite exponential density relative to the restricted whole-plane measure. The loops are separated from the complement. We use maps fixing zero so the surrounding condition is preserved.
* Under the counting measure the conditional interior is a fresh CLE in the loop domain, by nesting. For loops surrounding zero one can see this by starting outside a fixed disk, exploring the nested chain toward zero and summing the conditional expectation at each encountered loop. One can start at an enclosing loop and exhaust the plane. No restriction on the future interior is imposed in the sum. Mapping this fresh interior by $f$ gives the correct interior law by conformal invariance.
* By conformal covariance of the Miller–Schoug measure, the transported endpoint law and the law on the image carpet have the same null sets. The change of volume is a positive power of $|f'|$ and normalization adds only a positive constant for each carpet. The map is defined on a neighborhood of the filled loop, so the derivative is bounded above and away from zero there. The boundary has zero marking mass by definition. Equivalently one can use the unnormalized, locally finite product measure and localize to finite sets in applying Fubini.

Thus the mapping of the entire marked object by $f$ preserves null sets **in both directions** between these restrictions. All carpet marginals of probabilities absolutely continuous with respect to these measures satisfy Miller–Tian (1.2). We use this also for dilations.

## 2. The length transformation, including the outer loop

We require the following formula for each fixed such map, almost everywhere in the marked object and simultaneously for all continuous paths $P$ in its closed carpet:
$$
 \operatorname{len}_{D_{fX}}(fP)
   =\int_P |f'|^\theta\,ds_{D_X}.                                      \tag{1}
$$
Here $\theta>0$ is the distance exponent. We derive it because translation and scale covariance alone do not give (1), and an interior metric identity could leave boundary paths untreated.

Fix an equivalent probability on the source restriction. Mix the laws of $X,fX$ and $rX$ for every positive rational $r$, with positive weights. By Miller–Tian Theorem 1.3 on this one mixture, then 1.4–1.5, there is a single sequence $\epsilon\downarrow0$ along which the normalized tube distances converge in probability to a common positive deterministic multiple of the chosen strong metric on each member. Pass to a further sequence with almost sure simultaneous convergence. The convergence is uniform on point pairs of each fixed sample carpet: the varying-compact-space uniform topology reduces to this for identical underlying sets and a continuous limit. Use the scale axiom for all these rational $r$. Absorb the common multiple in the normalization $a_\epsilon$. In particular, writing $d_\epsilon$ for the infimum of the Euclidean areas of $\epsilon$-neighborhoods of paths, we have on $X$
$$
 \frac{d_{\epsilon/r}^{X}}{a_\epsilon}
  =r^{-2}\frac{d_\epsilon^{rX}(r\cdot,r\cdot)}{a_\epsilon}
  \longrightarrow r^{\theta-2}D_X .                                    \tag{2}
$$
There is no assumption of a limit for ratios of medians.

Fix $z\in X$ and positive rationals $a<|f'(z)|<b$. In a sufficiently small open disk about $z$ the stretch of $f$ on every pair lies between $a$ and $b$, by linear approximation with uniformly small derivative error on that disk. For any path $P$ in a concentric half-disk and all sufficiently small $\epsilon$,
$$
 a^2\,|B_{\epsilon/b}(P)|\le |B_\epsilon(fP)|
                      \le b^2\,|B_{\epsilon/a}(P)| .                    \tag{3}
$$
Indeed map the smaller tube into the image tube and pull the image tube back into the larger one. The half-disk leaves a uniform margin inside the chart and its image. The area factors come from the Jacobian. Tubes are planar, including the portions outside the carpet.

For endpoints $u,v$ sufficiently close to $z$ the infima for $d_{\epsilon/a}^X(u,v)$ and $d_\epsilon^{fX}(fu,fv)$ may be restricted to paths in the half-disk and its image, respectively, for all sufficiently small $\epsilon$ in our sequence. For example a path exiting the half-disk has area at least the tube distance from $u$ to some carpet point outside it. Uniform convergence in (2) and positive metric separation from that compact set bound this from below after normalization, uniformly for $u$ in a smaller neighborhood. The unrestricted normalized distance is smaller by continuity and uniform convergence if both endpoints are near $z$. The image argument is identical. This argument only needs near minimizers.

Use the source restriction for the upper bound in (3) and the image restriction for the lower bound. Taking limits gives, locally on all pairs,
$$
 a^2 b^{\theta-2}D_X(u,v)
 \ \le\ D_{fX}(fu,fv)\ \le\
 b^2 a^{\theta-2}D_X(u,v).
$$
The constants tend to $|f'(z)|^\theta$. For any prescribed positive error choose a finite cover by these neighborhoods with both constants within that error of the continuous weight everywhere on the neighborhood. Subdivide a path so each piece lies in one neighborhood and apply the comparisons to the suprema of partition sums there. Add and send the error to zero. A fixed finite cover with positive lower constants also treats infinite length. This proves (1) without excluding any point of $L$.

## 3. First variations that test the image by a fixed polynomial

Fix a complex polynomial $p$. Let $v$ be its polynomial primitive with $v(0)=0$. On a disk $V$ of radius two, use the local flow
$$
 \partial_t f_t(z)=v(f_t(z)),\qquad f_0(z)=z .
$$
For real $|t|<\delta$ small enough the flow exists on a neighborhood of the closed disk, is univalent there by uniqueness, fixes zero, and $f_t(V)$ contains the closed unit disk. These statements follow by applying the local flow also at negative times. Put $w_t(z)=|f_t'(z)|^\theta$. Differentiation gives
$$
 \partial_t w_t(z)=\theta w_t(z)\operatorname{Re}p(f_t(z)).             \tag{4}
$$

Take a source marked sample with filled loop in $V$. In its **fixed** metric set
$$
 H(t)=\inf_{P:x\to y}\int_P w_t\,ds_{D_X}.
$$
On compact time intervals all weights are uniformly positive and have bounded time derivative. Comparing integrals on the same paths gives local Lipschitz continuity of $H$, since it is bounded above using a fixed geodesic. For almost every $t$ it is differentiable. At each such time, every minimizing path gives the same derivative of its own weighted length: that differentiable function majorizes $H$ with equality at $t$. Minimizing paths exist by compactness and the positive continuous weight, or at the times where (1) holds by pulling back an image geodesic.

This use of differentiability can be interchanged with the random sample. For instance infima of continuous-weight lengths are universally measurable by projection on continuous path space. Length is Borel by partition sums, and weighted length follows by approximation on subintervals using lower and upper values of the weight. Graphs of continuous paths constrained to the compact carpet and endpoint constraints are measurable. Differentiability of a Lipschitz function at a time can be tested by limits of rational difference quotients. One can work with completed measures in Fubini. Similarly failure of equality between two geodesic integrals is measurable by projecting the pair of paths with the constant-speed equations tested at rational parameters.

It follows that we may fix one deterministic time of differentiability for almost every source sample. For this fixed time (1) holds almost surely as well. Every geodesic in the image pulls back to a minimizing path for $H(t)$. By (1) on all subpaths and (4), its integral of $\operatorname{Re}p$ against image arclength equals $H'(t)/\theta$. This holds for all image minimizers at once. Push forward and use the equivalence in §1. Thus for $\mathcal M$-almost every marked loop in the unit disk, **all** geodesics between the marked points have the same integral of $\operatorname{Re}p$ in their own arclength. Using a flow ensures the test at the image is exactly the prescribed polynomial. The time can be different for each test. Intersect these full-measure statements for $p=z^j$ and $p=i z^j$, $j\ge0$, and use real linear combinations.

## 4. A single differing arc suffices

For equal endpoints the constant path is forced. Otherwise parametrize two geodesics by arclength from $x$. A shared point occurs at the same parameter, its distance from $x$. If the maps differ, take one component $(s,t)$ of the open set of disagreement. Replace the first geodesic on just $[s,t]$ by the second. The path is still a geodesic: the length is unchanged and equals endpoint distance, so every subpath minimizes. By §3 and cancellation of the unchanged pieces the two arcs on $[s,t]$ have equal integrals of the real part of every complex polynomial.

The arcs are simple and meet exactly at their two ends. Their union is a Jordan curve $J$. Real parts of polynomials are uniformly dense in the continuous real functions on $J$. Indeed use a conformal map from the Jordan interior to the disk, extending homeomorphically to the boundary by Carathéodory. Approximate the transported boundary data by real trigonometric polynomials, which are real parts of holomorphic polynomials on the circle. Compose these holomorphic polynomials with the map to the disk and apply Mergelyan on the **filled** Jordan domain, whose complement is connected. This proves the density claim even for rough arcs.

The two finite arclength measures on $J$ would therefore coincide. Each assigns mass $t-s>0$ to its own open arc and zero to the other. This contradiction proves uniqueness. The argument for marked-loop intensity implies the required almost sure conditional statement by §1. Rescaling the parameter to $[0,1]$ gives exactly the prescribed speed.

As a separate consequence, the annealed positive endpoint distance is absolutely continuous with respect to Lebesgue measure. Indeed for any Lebesgue-null subset of $(0,\infty)$, apply Fubini to the dilations $f_t(z)=e^t z$ on the same larger disk. Each positive distance is multiplied by $e^{\theta t}$ and hits that set for a null set of times. Transfer back by §1 as above.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091467/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13673)

[Miller and Tian](https://arxiv.org/pdf/2511.16208), (1.2)–(1.3), Definition 1.2, Theorems 1.3–1.5 and Conjecture 1.12. [Miller and Schoug](https://arxiv.org/abs/2201.01748) for the canonical conformally covariant volume measure.

[Ang, Cai, Sun and Wu](https://arxiv.org/pdf/2409.16547), Theorem 1.1, for the full-plane CLE loop intensity. [Zhan, SLE loop measures](https://users.math.msu.edu/users/zhan/loop.pdf), Theorem 5.1, for restriction and conformal invariance of the unrooted subdomain measure.

[Mergelyan's approximation theorem](https://encyclopediaofmath.org/wiki/Mergelyan_theorem) on a filled Jordan domain.
