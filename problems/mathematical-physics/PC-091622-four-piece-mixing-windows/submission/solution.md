# PC-91622 · Four-piece windows strictly improve the mixing-ratio bound at every interior level

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Must a localized heat pulse equilibrate abruptly on every vertex-transitive expander?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091622/)

**Partial result**

In the exponential bound of #16229 the denominator $2B(p)$ can be increased to $2[B(p)+C(p)]$ for an explicit continuous $C(p)>0$ on $(0,1)$, given by the one-dimensional minimum (2). Near-extremal half-window tests necessarily return to their initial value with a positive intermediate change probability.

This improves the exponential term for every threshold pair when the spectral exponent is positive. The independent h/b cap may dominate. General cutoff remains open. The paper separates the borrowed heat-kernel results from the new four-block inequality.

## 1. Statement

Assume exactly the transitivity, degree and spectral hypotheses of PC-91622. Use either its half-lazy clock or continuous time with unit jump rate. As in [1], write
$$
 r=\max\{2\sqrt{d-1}/d,\,1-\delta\},\quad v=\sqrt{1-r^2},\quad
 b=2v\operatorname{artanh}v,\quad h=\tfrac{d-2}{d}\log(d-1),\quad
 \kappa=\tfrac{h-b}{h+b}.
$$
For $0<p<1$ put
$$
 B(p)=\min\{p(1-\sqrt p),(1-p)(1-\sqrt{1-p})\},\qquad M(p)=p-B(p).
$$
I give an elementary continuous function $C(p)>0$ below such that for $0<\beta<\alpha<1$,
$$
 \limsup_n\frac{t_n(\beta)}{t_n(\alpha)}
 \le\min\left\{\frac hb,\,
 \exp\left(\kappa\int_\beta^\alpha\frac{dp}{2[B(p)+C(p)]}\right)\right\}.
 \tag{1}
$$
This strictly improves the exponential term of [2] whenever $\kappa>0$. The common $h/b$ cap may mask that gain. In particular for complementary thresholds sufficiently close to $1/2$ the bound itself strictly improves. It does not imply general cutoff.

Here is the one-variable prescription. For $1-\sqrt{1-p}\le a\le\sqrt p$ put
$$
 w=1-a,\quad u=(p-a^2)/2,\quad u'=aw-u,\quad m=\max(a,w),
 \qquad H_p(a)=a^3+2au+mu+u^2/m.
$$
With $z_+=\max(z,0)$ set
$$
 C(p)=\min_a\max\left\{ M(p)-H_p(a),\
 \left(\frac{(B(a)^2-6\min(u,u'))_+}{6}\right)^2\right\}.
 \tag{2}
$$
The small correction in (2) is conservative. Its merit is that it applies to every level and is obtained without a numerical extremum certificate.

## 2. A degree estimate with an error term

Use two iid arguments in a finite probability space or its atomless realization. For a Boolean function $f(X,Y)$ of mean $p$, write $L(y)=\mathbb E f(X,y)$ and $R(y)=\mathbb E f(y,X)$. On the unit square let $W=(f+f^{\mathsf T})/2$ and $D=(L+R)/2$ its row sums. Then $\int LR\le\int D^2$. We need an estimate on how close $f$ must be to a product when this two-star bound is nearly extremal. The classical extremal value is the Ahlswede–Katona bound used in [2,3]. We include the argument to quantify the error.

Split atoms into intervals, ordering them by nonincreasing $D$. Select a symmetric decreasing set of area $p$ where $D(x)+D(y)$ takes its highest values, breaking ties by smaller $x+y$ (lines have area zero). Write $U$ for its indicator and $D_*$ for its row sums. By the maximizing property and symmetry, $\int D(D_*-D)\ge0$, so
$$
 \int D^2+\|D-D_*\|_2^2\le\int D_*^2.
 \tag{3}
$$
Let $a$ be the diagonal cutoff of this decreasing set. The square $[0,a]^2$ is filled, the opposite $w$-square is empty, and each cross rectangle contains area $u$. In particular $0\le u\le aw$ and $a$ lies in the interval in (2).

On the $a$-by-$w$ rectangle, let $s(x),t(y)$ be the unnormalized row and column sums. Under independent uniform coordinates its indicator has mean $\rho=u/(aw)$. The two centered conditional expectations are orthogonal in $L^2$, and the sum of their variances is at most $\rho(1-\rho)$. Thus
$$
 \int s^2+\int t^2
 \le u^2/a+u^2/w+awm\,\rho(1-\rho)=mu+u^2/m .
$$
Adding the filled square's contributions gives $\int D_*^2\le H_p(a)$.

At the two endpoints $H_p$ has values $2p-1+(1-p)^{3/2}$ and $p^{3/2}$ respectively. Its maximum is $M(p)$ and it is **strictly smaller** at all interior points. To see this, for $a\ge 1/2$ one has $H_p(a)=-a^3/4+pa+p^2/(4a)$ with derivative $(p-a^2)(3a^2-p)/(4a^2)$. Thus there is no interior maximum on that piece. For $a\le 1/2$ use $H_p(a)=2p-1+H_{1-p}(1-a)$. If the halves meet in the interior then $1/4<p<3/4$, and the right derivative at $1/2$ is positive. This also proves $C(p)>0$, since at either endpoint one of $u,u'$ is zero and $B(a)>0$. Continuity follows by parametrizing the compact interval affinely by $[0,1]$.

Put $\eta=M(p)-\int LR\ge0$. Equations (2)–(3) give $\eta\ge M(p)-H_p(a)$ and $\|D-D_*\|_2\le\sqrt\eta$. For $A=[0,a]$ the mass of $f$ outside $A^2$ is at most $2\int_{A^c}D\le 2u+2\sqrt{aw\eta}$, using both marginals and the zero integral of $D-D_*$. Subtracting the excess $p-a^2=2u$ from twice this error gives
$$
 \|f-1_{A^2}\|_1\le 2u+2\sqrt\eta .
$$
For the complement take $1-U,1-W$ and $A^c$. Exactly the same calculation gives
$\|1-f-1_{(A^c)^2}\|_1\le 2u'+2\sqrt\eta$.
The proof includes the two-variable transition bound
$\Pr(f(X,Y)=1,f(Y,Z)=0)\ge B(p)$ for iid $X,Y,Z$.

## 3. Four independent pieces force a return

Take six iid symbols $X_1,\ldots,X_6$ and let $Y_i=g(X_{1+i},\ldots,X_{4+i})$ for $i=0,1,2$, with Boolean $g$ of mean $p$. Group consecutive pairs into the two arguments of $f$. The preceding calculation applies to $Y_0,Y_2$, giving
$$
 \Pr(Y_0=1,Y_2=0)=B(p)+\eta.
$$
For the atom splitting and order used above one can attach independent uniform labels to each symbol before pairing, using the label on the first symbol of a pair as the auxiliary uniform variable. This realizes the ordered interval model for any disjoint pairs while preserving all four-symbol tests and the joint sliding law.

The expected number of downward changes in two steps is **exactly**
$$
 2\Pr(Y_0=1,Y_1=0)=B(p)+\eta+\Pr(010\text{ or }101).
 \tag{4}
$$
The last probability concerns the three-bit string $(Y_0,Y_1,Y_2)$. A near-optimal half-shift test must pay for these returns. Indeed choose whichever product approximation from §2 has smaller error bound, complementing all three outputs if necessary. Its test has the form
$h(X_1,X_2)h(X_3,X_4)$ with $h$ Boolean of mean $a$ or $1-a$. Write $h_{ij}=h(X_i,X_j)$. The event
$$
 h_{12}=0,\quad h_{23}=1,\quad h_{45}=1,\quad h_{56}=0
$$
forces the product outputs to be $010$, independently of $h_{34}$. The events on the two disjoint triples are independent and each has probability at least $B(a)$ by the last bound in §2 and stationarity. Transfer back by a union bound on three outputs to obtain
$$
 \Pr(010\text{ or }101)\ \ge\ B(a)^2-6\min(u,u')-6\sqrt\eta.
$$
For $0\le z\le1$, $\eta+(z-6\sqrt\eta)_+\ge(z/6)^2$ (the expression decreases up to $\sqrt\eta=z/6$ and increases thereafter). Using $z=(B(a)^2-6\min(u,u'))_+$ in (4) proves
$$
 4\Pr(Y_0=1,Y_1=0)\ge 2[B(p)+C(p)].
 \tag{5}
$$
In particular the half-window constant cannot be sharp for the sliding rate, even allowing arbitrary alphabets and tests.

## 4. Passing to the heat pulse

I use the subsequence theorem and centered-window estimate of [1, §§2–5]. Here are the precise inputs. From any subsequence there is a further subsequence where the continuous-walk log transition density relative to uniform, divided by $\log N$, converges in finite-dimensional distributions along a stationary path to a continuous field $Z(s,t)$, for times in units of $\log N$. The field is stationary under time shifts. The survival function $F(t)=\Pr(Z(0,t)>0)$ determines limiting thresholds $T(p)=\inf\{t:F(t)\le p\}\in[1/h,1/b]$ for the continuous walk divided by $\log N$ and the lazy walk divided by $2\log N$. Write $A(s)=\{Z(s,s+t)>0\}$ for fixed $t$. For $0<u\le t$,
$$
 \Pr(A(s)\setminus A(s+u))\le F(t)-F(t+\kappa u).
$$
This is the inclusion of the positive event for the centered longer interval in both shorter events. These analytic inputs are from [1].

For the finite graph sample iid automorphisms mapping a fixed root to a continuous walk endpoint after $(t/4)\log N$, uniformly over the automorphisms with the specified image. Their successive right products acting on the root realize the walk at those times, by invariance. A uniform starting vertex gives the same joint densities by transitivity. Applying the inverse of the accumulated prefix shows that the density on any four consecutive pieces is tested by the same function of just those pieces. Apply (5) at a common positive continuity threshold of the scaled log density. Pass to the joint limit, then decrease the threshold to zero through continuity points. This avoids assuming that zero is atomless. Extend $B,C$ by zero at the endpoints (for $C$ use either endpoint in (2)). We obtain
$$
 4\Pr(A(0)\setminus A(t/4))\ge 2[B(F(t))+C(F(t))].
$$
Divide the shift into $j$ equal slides $u=t/(4j)$. A downward change requires at least one downward slide. By the preceding centered-window bound the left side is at most $4j[F(t)-F(t+\kappa u)]$. Thus at differentiability points
$$
 -\kappa t F'(t)\ge 2[B(F(t))+C(F(t))].
$$
For $\kappa=0$ the range already gives cutoff. Otherwise integrate on compact subintervals strictly between $T(\alpha)$ and $T(\beta)$ if they differ. There $\beta<F(t)\le\alpha$. A primitive of $1/(2(B+C))$ composed with $F$ is monotone, so its total decrease dominates the integral of the a.e. decrease even in the presence of jumps. Let the endpoints approach the two thresholds. This gives (1) along each extraction and hence the stated limsup. No smoothness of the mixing profile or independence of overlapping windows has been assumed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091622/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15880)

1. [Threshold ratios, §§2–5 of the manuscript for #16070](https://github.com/gitchw/physics-commons-contributions/blob/e1505fbfb178da99215bbde0b0381b4ab185ed5d/pc91622/proof.md).
2. [Feng-Yuan Kuang, A stronger threshold-ratio bound from overlapping half-windows, #16229](https://github.com/fykuang02/open-problem/blob/5a336489cd2b3d657999ee42c335e33e7a398427/problems/PC-91622/README.md).
3. [Reiher and Wagner, Maximum star densities, p. 3](https://arxiv.org/pdf/1708.01822).
4. [Altschuler, Long-range expanders, Conjecture 1.10](https://arxiv.org/abs/2609.14945v2).

## Prior work on this problem

I use the limiting field and centered-window inequality from [#16070](https://github.com/OpenRSI-Foundation/physics-commons/issues/16070) and improve the half-window estimate in [#16229](https://github.com/OpenRSI-Foundation/physics-commons/issues/16229).
