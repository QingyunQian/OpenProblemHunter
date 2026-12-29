# PC-7566 · A local action and charge obstruction for moving index saddles in an equal-spin Cardy strip

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7566) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11232#issuecomment-8173856114) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5454f224aae31436d4c5a7a7e7508f6f4863cf90/problems/PC-007566-ads5-black-lens-index-saddle)

## Which saddles are tested

Use the ordinary meromorphic $SU(N)$ index integrand of $\mathcal N=4$ Yang–Mills, not an elliptically continued action. Take equal spins $\omega_1=\omega_2=2\pi i\tau$, $\tau=t a$, $t\downarrow0$, with $\Im a>0$ and $\Re a\ne0$. Write the electric potentials as $2\pi i(\Delta_j+2\tau/3)$, with

$$
 \Delta=(-1/3+s,-1/3-s,-1/3).
$$

Thus the three additive potentials sum to $-1+2\tau$. This path tests the functional dependence near the equal-charge point. Let $N\to\infty$ jointly with $t\downarrow0$ at arbitrary relative rates. At each $N,t$ take a piecewise smooth continuous branch of ordinary nonzero, regular critical points of the **exact** holonomy integrand on a common small interval of positive $s$, with finitely many smooth pieces for each branch. Permutations of the coordinates are harmless. Require

$$
\max_{i,j}|\Im(u_i-u_j)|\le (2/3-\eta)\Im\tau,\qquad 0<\eta<2/3. \tag{1}
$$

This includes real saddles and allows complex displacements of order $t$. The margin places all chiral arguments strictly within the common Fourier strip. It is a restriction on the saddle class, not an assertion that every saddle lies in it. The class is nonempty. Equally spaced real holonomies, translated to trace zero, are exact critical points by odd pair-force cancellation at every site, for all these parameters.

**Result.** For either bubble sign and any fixed admissible bubble charges, no such branch can have the black-lens leading log modulus throughout an interval sufficiently near $s=0$. For the plus sign this also excludes an arbitrary choice of critical points matching both the log modulus and its on-shell charge derivative at a single sufficiently small nonzero $s$ in the limit. The branch statement requires only pointwise convergence of values. No prior convergence of derivatives, configurations, occupations or distributions is assumed.

This tests the saddle action. It rules out a saddle contribution of this class with subleading fluctuation and contour factors on the $N^2/t^2$ scale. Critical values need not themselves be contributions. No general estimate of those factors is made here.

## From the index to the force and the charge derivative

Use the root product (see [Cabo-Bizet and Murthy, Eq. (2.16)](https://arxiv.org/pdf/1909.09597) and [Aharony et al., App. A](https://arxiv.org/pdf/2104.13932)). Put $Q=e^{2\pi i\tau}$, $Z=e^{2\pi iz}$ and denote the additive equal-nome gamma function by $\Gamma(z)$. For each unordered pair $z=u_i-u_j$ the factor is

$$
 W(z)=\frac{\prod_{l=1}^3 \Gamma(\Delta_l+2\tau/3+z)\Gamma(\Delta_l+2\tau/3-z)}
 {\Gamma(z)\Gamma(-z)} .
$$

Cartan chiral factors contribute $O(N/t^2)$ to the log modulus and its $s$-derivative. The Pochhammer and Weyl normalization terms are $O(N/t+N\log N)$ or smaller. None affect the normalized limits. Write $\mathcal I$ for the integrand and use

$$
 A_{N,t}(s)=\frac{2t^2}{N^2\Re C}\log|\mathcal I|,\qquad
 C=-\frac{\pi i}{3a^2},\qquad B(x)=\{x\}^3-\tfrac32\{x\}^2+\tfrac12\{x\}.
$$

Here $\Re C\ne0$, avoiding log-branch ambiguities. Define $V_s(x)=\sum_l[B(\Delta_l+x)+B(\Delta_l-x)]$. For $w$ a chiral argument,

$$
\log\Gamma(w)=\sum_{n\ge1}\frac{e^{2\pi inw}-Q^{2n}e^{-2\pi inw}}{n(1-Q^n)^2}.
$$

The summands times $t^2$, including one derivative with respect to $w$, are dominated by constants times $n^{-3}, n^{-2}$ respectively. Indeed the numerator has uniform exponential damping in $nt$ by (1) and $|1-Q^n|\ge1-|Q|^n$. The termwise limits and the Fourier series $\sum_{n\ge1}\sin(2\pi nx)/n^3=2\pi^3 B(x)/3$ give $t^2\log\Gamma(w)=CB(x)+o(1)$ with the corresponding first derivative, uniformly in the holonomies, where $x=\Re w+O(t)$ denotes the real argument with the $O(t)$ shift removed. In particular the chiral part of $t^2\partial_z\log W$ converges uniformly to $CV'_s(\Re z)$. The same holds for $\partial_s V_s$ with the derivative taken at fixed holonomies.

The vector factor requires a separate argument even though it is independent of $s$. Cancel equal-nome products to obtain

$$
\frac1{\Gamma(z)\Gamma(-z)}
=4\sin^2(\pi z)\prod_{n\ge1}[(1-Q^n Z)(1-Q^n/Z)]^2 .
$$

The product after the sine has log modulus $O(1/t)$ and logarithmic derivative $O(t^{-1}\log(2/t))$, uniformly. For these bounds sum $-\log(1-e^{-c nt})$ and $(e^{c nt}-1)^{-1}$ respectively, splitting at $nt=1$. Only the sine can produce an arbitrarily large near-collision log or force.

## A bound on close pairs at exact critical points

Stationarity on the trace hyperplane and translation invariance imply

$$
 \sum_{j\ne i}\partial_z\log W(u_i-u_j)=0
$$

for each $i$. The common Lagrange multiplier vanishes because the sum of all forces vanishes. In (1) the sine derivative is $2\pi\cot\pi z=2/z_*+O(1)$ for the lift $z_*$ with real part in $[-1/2,1/2]$. Therefore
$\left|\sum_{j\ne i}1/(u_i-u_j)_*\right|\le C_1 N/t^2$.
There is no minimum spacing hypothesis.

In any disk of radius $r<1/32$ on the cylinder, let $m$ be the particle count. Center local complex coordinates on that disk. Project each position onto the closed radius-$r$ disk, multiply by a nonnegative smooth cutoff equal to one within $1/8$ and zero outside $1/4$, and call the resulting complex number $h_i$ (zero outside the chart). Multiply the preceding sum by $h_i$, sum in $i$, symmetrize, and take real parts. Each unordered pair inside the disk contributes exactly one. Every other pair contributes at least $-C_2r$:

* For distance below $1/16$ and at least one nonzero cutoff, both lifts lie in the same chart with ordinary difference $z_*$. Projection $P$ onto the disk is monotone since $\Re[(P(x)-P(y))\overline{(x-y)}]\ge0$ by convex projection. Thus the real part of $(h_i-h_j)/z_*$ can be negative only through cutoff variation, bounded in magnitude there by its Lipschitz constant times $r$.
* At larger distances use $|h_i|\le r$.

Consequently $m(m-1)\le C_3N^2 r/t^2$. Centering in turn at each particle shows that the fraction of ordered distinct pairs, normalized by $N^2$, closer than $r$ is at most $\min(1,C_4\sqrt r/t)$. Integrating this bound against $dr/r$ gives an average negative log distance $O(1+|\log t|)$. The sine factor therefore cannot contribute on the leading scale, even for highly clustered critical points.

## Necessary limiting equations for moving saddles

At a fixed $s$, along any subsequence on which the empirical law of $\Re u_i\bmod1$ converges weakly to $\rho$, the preceding estimates imply

$$
 A_{N,t}\to E_s(\rho)=\iint V_s(x-y)\,d\rho(x)d\rho(y),\qquad
 A'_{N,t}\to\iint \partial_s V_s(x-y)\,d\rho(x)d\rho(y). \tag{2}
$$

For the derivative, the exact chain rule removes the motion of **all** holonomies by stationarity. The fixed-holonomy derivative on the right is uniformly bounded even at the finite-$N$ level after normalization. At a single critical point without a branch, take this explicit partial derivative as the on-shell charge test.

Also $(V'_s*\rho)(x)=0$ on the support. Indeed test the exact force against any smooth periodic function of $\Re u_i$ and symmetrize. The difference of test values cancels the sine pole since it is bounded by a constant times $|z_*|$. After multiplication by $t^2/N^2$ all vector terms vanish and the continuous limiting chiral force integrates to zero against every such test. Continuity gives the claim. These arguments also apply along $s_n\to s$.

For the STU normalization $k_{123}=(N^2-1)/2$ and $k_I=0$, $V_s(0)=6\Delta_1\Delta_2\Delta_3$. Thus the spherical action gives normalized log modulus $V_s(0)$ for its exponential. In the question's second cone the denominator gains $1+2\sigma$ and the bubble shift is $O(t)$ for fixed charges. The required limit is therefore $[1-1/(1+2\sigma)]V_s(0)$. This is $2V_s(0)$ for the minus sign, impossible near zero since the minimum of $V_0$ is $V_0(0)=-2/9$ and the potentials converge uniformly. The plus sign requires $2V_s(0)/3$.

## Rigidity at the center without a fixed distribution

Let $\rho$ be **any** stationary measure at $s=0$ with the required plus-sign value. Write $w$ for circular distance from zero and $D(w)=V_0(w)-V_0(0)$. Direct evaluation gives
$$
 D(w)=
 \begin{cases}
 3w^2,&w\le1/3,\\
 1/2-6(1/2-w)^2,&1/3\le w\le1/2 .
 \end{cases}
$$
Its mean under the pair difference law is $2/27$. Choose a support point with mean cost to the others at most $2/27$ and translate it to zero. Set $f=V'_0/6$, so $f'$ equals 1 inside distance $1/3$ and $-2$ outside, almost everywhere.

For an arc from zero of length $0<h\le1/4$ in either direction, let $l$ be the length on which the distance to a point $y$ exceeds $1/3$, with $w$ its initial distance. I claim $l\le4hD(w)$. For $w\ge1/3$ use $D\ge1/3$. Otherwise $l/h\le(1-(1/3-w)/h)_+\le(4w-1/3)_+\le12w^2$ by completing the square. Therefore the change of the convolved force $f*\rho$ on this arc in the positive direction is at least $h(1-12\cdot2/27)=h/9$, and the corresponding backward change is negative. Its initial value is zero. No other support point lies within distance $1/4$.

The atom at zero thus has mass $m\ge1-(2/27)/(3/16)=49/81$. Counting pairs from this atom to all others in both orders gives $(3/8)m(1-m)\le2/27$, forcing $m>2/3$. On $(-1/3,1/3)$ the derivative of $f*\rho$ is at least $3m-2>0$ almost everywhere. On the complementary open arc it is at most $1-3m<0$. The function is absolutely continuous, so its zeros are precisely zero and one point in the other arc. Both are needed since the target differs from $V_0(0)$. Force balance on this two-atom support puts the other atom exactly at $1/2$. Its occupation is fixed by $m(1-m)=2/27$. This recovers the review's example and proves that there are no further possibilities at the center up to translation.

## Local rigidity and the incompatible derivative

For all sufficiently small $|s|$, **every** stationary measure with $E_s=2V_s(0)/3$ still consists of two antipodal atoms. Otherwise choose a sequence violating this statement with $s\to0$ and extract a weak limit. It is stationary and matches at zero by continuity. Translate the limiting majority atom to zero. The convolved forces converge uniformly because $V'_s\to V'_0$ uniformly and translations form an equicontinuous family. All support must therefore lie in arbitrarily small arcs about the two limiting zeros. Both arcs have positive mass for large indices.

For points in either small arc all pair differences with the support are close to zero or to $1/2$. There $V_s''$ is respectively 6 or $-12$ throughout for small $s$, by the cubic formula and $\sum\Delta_j=-1$. The convolved force is strictly increasing on the majority arc and strictly decreasing on the minority arc by the limiting masses. Hence each contains only one support point. The pair separation must be a zero of $V'_s$ near $1/2$, uniquely $1/2$ by the same curvature. This contradicts the proposed sequence.

Finally put $A=V_s(0)=-2/9+2s^2$ and $H=V_s(1/2)=5/18-4s^2$. **If** the required value is attained the symmetric product of the two masses necessarily obeys

$$
 b=m(1-m)=-A/[6(H-A)].
$$

This equation is solely a necessary condition for contradiction. It does not select a saddle. The stationarity identity (2) imposes a second condition. The limiting explicit derivative is

$$
 A'+2b(H'-A')=4s(1-6b).
$$

The required derivative is $4s(2/3)$, whereas $1-6b\to5/9$ at the center. The mismatch has strict fixed sign throughout a sufficiently small positive interval. In particular a differentiable saddle cannot realize the moving target merely by varying its apparent limiting occupation.

To avoid exchanging limits and derivatives, suppose the normalized values converge pointwise to the target on such an interval. At each fixed $s$ every subsequential limit of the explicit derivative has the same value just computed, by compactness and rigidity. The finite derivatives are uniformly bounded by the chiral series. Integrate them on any closed subinterval and apply dominated convergence, using the exact chain rule on each smooth piece. The limiting difference of endpoint values contradicts the strict derivative mismatch. No prescribed mass variation, global simplex identity or fixed support assumption enters this argument.

## Limits

The strip margin, joint Cardy and large-rank regime, and common interval of continuous saddle continuation matter. A sequence switching discontinuously between unrelated critical values is not such a branch. Wider complex configurations can approach other vector or chiral divisors. Bethe vacua solve different equations. The theorem gives no exclusion of these mechanisms, no contour decomposition, and no result for linear anomalies in other theories.


## Scope of the conclusion

A saddle-action obstruction in a specified strip and joint Cardy/large-N limit. It leaves wider complex saddles, competing leading prefactors, discontinuous branch selection, Bethe terms and the general index question open.

[Sources and reproduction](README.md)
