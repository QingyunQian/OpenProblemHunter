# Phase-sensitive cap intersections and the optimal loss threshold for all dimensions at least 13

We prove the assertion in [PC-90342](https://github.com/OpenRSI-Foundation/physics-commons/issues/3139) for

$$
k=d-1\ge2,\qquad 1/2<p<1,\qquad L=kp/(1-p)\ge12.
$$

In particular this includes **every visibility in the question for every $`d\ge13`$**. There is no outcome bound beyond finiteness. Our certificate proves sufficiency for arbitrary POVMs with a separate loss outcome. [Sekatski](https://arxiv.org/abs/2304.08548) supplies the projective upper bound.

We build on [Titov #3327](https://github.com/OpenRSI-Foundation/physics-commons/issues/3327) (shares and the earlier qubit solution), [Zhang and Cui #3345](https://github.com/OpenRSI-Foundation/physics-commons/issues/3345) (simplex coordinates) and especially [their #3346](https://github.com/DelicateNorman/pc-90342-cap/blob/8440b6586452348d5c52b3eceb4d60a8f08f2bac/submission/proof.md) (positive-part inequality and signed moments for $`L\ge64`$). We lower 64 to 12. For separated caps we enforce a real-coordinate constraint discarded by the spectral sum estimate. For close caps we fit two independent simplex coordinates jointly, avoiding the cost of a common balanced annulus. The open range left here after the qubit result is $`3\le d\le12,\ 1/2<p<12/(d+11)`$.

## 1. Reduction

Put $u=1-p$ and let $\mu$ be Haar probability on unit vectors in $\mathbb C^d$. Write $`P_z=zz^*`$ and $`C_i=\{z:|e_i^*z|^2\ge p\}`$ for unit axes $`e_i`$. Set $`s=|e_i^*e_j|^2`$, $\delta=1-s$, $h=\sqrt{L\delta}$. For any Hermitian test put $`g=z^*Hz`$ and $`g_\pm=\max(\pm g,0)`$. Expectations below condition on $`C_i`$. We prove

$$
\mathbb E[{\bf1}_{C_j}g_+]\le s\,\mathbb E|g|. \tag{1}
$$

For completeness, spectrally refine any input into $`a_iP_{e_i}`$ summing to identity. With $`S=\sum_i a_i{\bf1}_{C_i}`$ set $`b_i=a_i{\bf1}_{C_i}/S`$ where $`S>0`$, zero elsewhere. The compact convex set of integrals $`\int r_i P_z\,d\mu`$, $`0\le r_i\le b_i`$, has support $`\int b_i g_+\,d\mu`$ by pointwise maximization and weak-star compactness. Using $1/S\ge2-S$ on $`C_i`$, (1) and $`\sum_j a_j|e_i^*e_j|^2=1`$, this support is at least

$$
a_i\mu(C_i)(2\mathbb E g_+-\mathbb E|g|)=a_i\int_{C_i}g\,d\mu.
$$

Hence a response exists for the target $`a_i\int_{C_i}P_z\,d\mu`$ by separation. The shares sum to at most one. Assign all surplus probability to loss, resolving any exceptional null set by loss too. The overlap on the whole sphere has density $`k(1-x)^{k-1}`$, so $`\mu(C_i)=u^k`$ and the conditional mean overlap is $p+u/d$. Therefore the parent $`d P_z\,d\mu`$ gives the required noisy effects at $\eta=d u^k$, with loss $`(1-\eta)I`$. Combine refined outcomes. This parent is independent of the input.

The cases $s=0,1$ follow from disjointness and the trivial bound respectively. Assume $`0<s<1`$.

## 2. A cap norm bound

We use $`\|g\|_2\le(12/5)\|g\|_1`$. In coordinates $`z=(\sqrt{1-ut},\sqrt{ut}\,\xi)`$ after phase removal, $t$ has density $kt^{k-1}$ on $`[0,1]`$, and $\xi$ is an independent uniform complex unit vector in dimension $k$. Split $g$ into even and odd parts under $\xi\mapsto-\xi$. Their squared second norms add, and each first norm is at most $`\|g\|_1`$.

In a transverse eigenbasis the even part $V$ is affine on a uniform simplex with coordinates $`1-t,t|\xi_1|^2,\ldots,t|\xi_k|^2`$. This follows from the uniform squared moduli law and the density of $t$. Put $`M=\mathbb E|V|`$. We claim

$$
\mathbb E V^2\le(1+25/9)M^2.
$$

Constants are immediate. For independent $V'$ of the same law, $`|V-V'|`$ has log-concave survival on $`[0,\infty)`$ for nonconstant $V$. By symmetry it is twice the one-sided survival, which is log-concave by Brunn–Minkowski on the product simplex cut by a moving half-space. A log-concave survival $S$ with $`S(0)=1`$ satisfies $`S(x+y)\le S(x)S(y)`$ for $x,y\ge0$. Double integration gives second moment at most twice squared mean. Hence

$$
\operatorname{Var}(V)\le(\mathbb E|V-V'|)^2.
$$

To bound the latter first moment, let $`P=\Pr(V>0)`$, $Q=1-P$. Given each sign, the magnitude has log-concave survival by the same volume argument. Two independent samples of that magnitude have expected minimum at least half its mean since $`S(x)^2\ge S(2x)`$. Subtract twice the minimum on same-sign draws to get

$$
\mathbb E|V-V'|\le2M-P\,\mathbb E V_+-Q\,\mathbb E V_-.
$$

The weighted sum subtracted is at least $M/3$. This is immediate if both probabilities exceed $1/3$, or one is zero. Otherwise reverse sign as needed to take $`0<P\le1/3`$. For density $f$ at the interior cut zero, log concavity gives $`\Pr(V>x)\le P\exp(-xf(0)/P)`$ on the real line by the tangent at zero. Integrating on the positive half-line and using the complement on the negative side up to distance $`P\log(1/P)/f(0)`$ gives

$$
 \mathbb E V_+\le P^2/f(0),\qquad
 \mathbb E V_-\ge P(\log(1/P)-1+P)/f(0)\ge P^2/f(0).
$$

Thus the larger probability has the larger first moment. This proves the estimate.

The odd part is proportional to a real sphere coordinate times the independent factor $`Y=\sqrt{t(1-ut)/p}`$. Since $`p>1/2`$, $\sqrt t\le Y\le1$, so $`\mathbb EY^2/(\mathbb EY)^2\le1/\mathbb EY\le5/4`$. A sphere coordinate has second-to-squared-first-absolute ratio at most $\pi/2$ by multiplying by an independent Gaussian radius and using Cauchy–Schwarz. Finally $`1+25/9+5\pi/8<(12/5)^2`$.

## 3. Retaining the phase constraint for $h\ge 61/25$

Let $a=\sqrt{s}$, $r=p/u$, $`x=(1-a)/(1+a)`$, $`T=1-x=2a/(1+a)`$, and $`H_0=u(1-rx)`$. In the sum and difference basis the two tested amplitudes are

$$
\sqrt{(1+a)/2}\,z_+\ \pm\sqrt{(1-a)/2}\,z_-.
$$

Taking their mean square requires $`T|z_-|^2+\|z_\perp\|^2\le H_0`$. Assume $`H_0>0`$, since otherwise the overlap is null. Fix $`z_+\ge0`$. The other $k$ complex coordinates are uniform on the unit ball before conditioning, by the Haar simplex law and uniform phases. The ellipsoid fits inside because $`H_0/T\le1/2`$. Rescale its minus coordinate by writing $`z_-=\sqrt{H_0/T}\,w_1`$ and the others as $`\sqrt{H_0}\,w_\perp`$. Its probability divided by $`\mu(C_i)`$ is

$$
(1-rx)^k/T \le T^{L-1},
$$

using $`(1-x)^r\ge1-rx`$.

Both constraints together require

$$
|\Re w_1|\le B(1-\|w\|^2),\qquad
B^2=\frac{a H_0}{2(1-a)(1-H_0/T)}
$$

by the cross term and $`z_+^2\ge1-H_0/T`$. Slice the uniform real $`2k`$-ball at $`\Re w_1=y`$. The remaining radius squared is at most $`1-|y|/B-y^2`$. Dropping $y^2$ and integrating the remaining power $k-1/2$ bounds the retained fraction by

$$
\frac{2B\Gamma(k+1)}{\sqrt{\pi}\Gamma(k+3/2)}\le\frac{2B}{\sqrt{\pi k}}
$$

using log convexity of gamma. Moreover $B^2/k\le a^2/h^2$. Indeed $`r H_0/(1-H_0/T)=(1-x)r(1-rx)/(r-x)`$ decreases for $`1\le r<1/x`$, so evaluate it at one and use $L=kr$.

By Cauchy–Schwarz and §2 it suffices that

$$
(144/25) T^{L-1}\frac{2}{\sqrt{\pi}\,h}\le a^3.
$$

For $a\le0.711$ take $L=12$ and $h=2.44$ as lower bounds. The ratio $T^{11}/a^3$ is increasing. For $a\ge0.710$, use $`\log(1/T)\ge 2(1-a)/(1+3a)`$ and $`L\ge (2.44)^2/(1-a^2)`$. It suffices that

$$
a^3\exp\left(\frac{2((2.44)^2-1+a^2)}{(1+a)(1+3a)}\right)>
(144/25)\cdot2/(1.77\cdot2.44).
$$

The routine **separate** verifies both rational bounds. In the second it uses intervals of width $10^{-4}$ with the lower endpoint in numerators, upper in denominators and Taylor degree 12 from below.

## 4. Close caps and the three moments

Now $`0<h\le2.44`$ and $`2s-1>0`$. Put $`D=C_i\setminus C_j`$. Subtracting the left of (1) from its right gives

$$
\mathbb E[{\bf1}_D g_+]+(2s-1)\mathbb E g_- -\delta\,\mathbb E g.
$$

Only $`\mathbb E g>0`$ needs work. It suffices to minorize
$`\mathbb E[{\bf1}_D(g_++(2s-1)g_-)]`$ by $\delta\mathbb E g$. We may discard excess measure and integrate $f g$ against any remaining measure on $D$ with $`-(2s-1)\le f\le1`$.

Set $`e_i=e_1`$, $`e_j=\sqrt{s}e_1+\sqrt{\delta}e_2`$ in an orthonormal basis and choose the first amplitude nonnegative. Write

$$
|z_1|^2=p+uX/(k+1),\quad |z_2|^2=uY/(k+1),\quad c=-\cos\theta
$$

with $\theta$ the folded phase of $`z_2`$, uniform on $`[0,\pi]`$. The simplex law conditional on the first cap gives independent phase and joint density

$$
\rho_k(X,Y)=\frac{k(k-1)}{(k+1)^2}\left(1-\frac{X+Y}{k+1}\right)^{k-2}
$$

on the nonnegative triangle $X+Y\le k+1$, zero elsewhere. Both means are one. Average over the other directions and the phase reflection. The test becomes

$$
A+B X+C Y+F c\sqrt{Y}\sqrt{1+m X v},\qquad m=k/(k+1),\quad v=1/L,
$$

for real coefficients. This follows by expanding the quadratic and taking the residual diagonal average, so $\mathbb E g=A+B+C$. Using $\zeta=X/h$, membership in $D$ is precisely

$$
 \zeta < \frac{h(1+1/k-Yv)}{1-h^2v}
 +2c\sqrt{\frac{Y(1+1/k+Xv)}{1-h^2v}} . \tag{2}
$$

Indeed expand the second ray's squared overlap and require it below $p$.

## 5. Certified uniform boxes

Use the following parameter bands with $`L\in[L_0,L_1]`$, interpreting $1/\infty=0$.

| $`L_0`$ | $`L_1`$ | integer ranges for $k$ |
|---|---|---|
| 12 | 15 | 2, 3, 4–6, 7–15 |
| 15 | 20 | 2, 3, 4–6, 7–15, 16–29 |
| 20 | 30 | 2, 3, 4–6, 7–15, 16–29 |
| 30 | $\infty$ | 2, 3, 4–6, 7–15, 16–29, 30 and up |

These cover all cases since $`k<L`$. Use consecutive segments $`[a,b]`$ for $h$ of width $0.2$ from 0 to 2.4 followed by $`[2.4,2.44]`$. The table file chooses $n$ per case. Divide each of $`[0,\min(4,5/b)]`$, $`[0,\min(k_{\min}+1,5)]`$, $`[0,\pi]`$ uniformly into $n$ parts for $\zeta,Y,\theta$, respectively.

Let $`v_-=1/L_1`$, $`v_+=1/L_0`$, $`U_-\le1/k\le U_+`$ the reciprocal endpoints of the integer range. With box endpoints $`\zeta_0,\zeta_1,y_0,y_1,\theta_0,\theta_1`$ take $`x_0=a\zeta_0,x_1=b\zeta_1`$. Bound the first term of (2) below by

$$
a\min_{w=v_-,v_+}\frac{1+U_--y_1w}{1-a^2w}.
$$

The numerator is positive and the fractional linear function takes its minimum at an endpoint. For the second term use $`c\ge-\cos\theta_0`$ with a certified lower endpoint. For nonnegative lower endpoint use the lower square root with $`y_0,U_-,x_0,v_-,a`$. Otherwise use the upper one with $`y_1,U_+,x_1,v_+,b`$. Require the sum strictly above $`\zeta_1`$.

On retained boxes minorize the density by the minimum at $`(x_1,y_1)`$ over the finite $k$ range. For $k\ge30$ keep only $`H=x_1+y_1\le5`$ and use $`(870/961)e^{-H}`$ with a degree-27 lower Taylor bound. More explicitly the lower bound used is $`(870/961)\max(0,\sum_{j=0}^{27}(-H)^j/j!)`$. Indeed $`\log(1-x)\ge-x-x^2/(2(1-x))`$ suffices for $`H\le6(k+1)/(k+4)`$, which includes this interval. Multiply by $\Delta\zeta\,\Delta Y/n$ and round down in units of $10^{-14}$ to get $`w_i`$. The actual measure dominates the sum of uniform box measures of masses $`h w_i`$ by the Jacobian.

Let $`Z_i,Y_i`$ be the midpoints of $\zeta,Y$. Enclose the box average of the cross factor $c\sqrt Y\sqrt{1+mXv}$ by $`[l_i,u_i]`$. Independence within the uniform box gives the product of the mean of $-\cos\theta$, the exact mean $`2(y_1^{3/2}-y_0^{3/2})/(3\Delta Y)`$ and a factor between one and $`\sqrt{1+x_1/L_0}`$. All intervals round outward.

## 6. Finite proof and interpolation

For each endpoint $H=a,b$ and each sign $e=\pm1$ the checker certifies signed masses $`d_i`$ with

$$
 -(1-2b^2/L_0)w_i\le d_i\le w_i,\qquad
 \sum_i d_i(1,Z_i,Y_i)=(H,1,H)/L_0,\qquad
 \sum_i\min(e d_i l_i,e d_i u_i)>0. \tag{3}
$$

Linear interpolation gives the first two tests at every $H=h$ and preserves the third by concavity. Pick the sign of $F$ (either at zero). On each positive-mass box use $`f=d_i/w_i`$ in §4. The bounds in (3) keep $f$ admissible. Integrating gives at least

$$
h\sum_i d_i(A+h B Z_i+C Y_i)=\frac{h^2}{L_0}\mathbb E g\ge\delta\mathbb E g,
$$

since the cross contribution is nonnegative. This finishes (1). Signed masses appear only in a support inequality. Actual response probabilities in §1 are nonnegative.

### Reproduction

Run **python3 -IB check.py** in this directory with assertions enabled. The standard library and **boxes.json.gz** suffice. The exact comparisons form part of the proof. Cases follow the order of §5, then increasing segment. Within a case, boxes are ordered by increasing radial, transverse and angular indices with discarded boxes skipped. Entries give the order $n$ and four integer rows in units $10^{-14}$ in endpoint order, positive sign first. The routine **fix** makes three rational corrections on noncollinear cells before **verify** checks every bound, moment equality and cross inequality afresh. Square roots are bounded by integer square root at scale $10^{10}$ and its successor. For angles, Machin's formula with alternating bounds encloses $\pi$ to $10^{-14}$. The sine and cosine series at the lower approximation use 17 terms, with Taylor remainders below $10^{-15}$ (use degree 32 for both, or 33 for sine). Endpoint errors and errors of the sine differences divided by bin width are below $10^{-11}$ for $n\le40$ by the unit Lipschitz bounds and $`n/\pi<13`$. All decisions are rational. Floats are used only to print margins.

The checker verifies 260 cases and 1,040 policy rows. The smallest signed margin exceeds $0.000074$. **generate.py** is optional discovery code using SciPy. **audit.py** separately checks direct complex overlaps, densities and integrated cross factors numerically on 557,536 cell samples and tests 520 interpolated rows. The numerical diagnostics are supplementary. Earlier exploratory runs in the trace include a failed import in isolated mode and an overly coarse parameter split. The final generation and verification use the four bands above.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
