# The finite-string correction with arbitrary wiring

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Answer

Use the normalized currents, $Q,I,W,w,a,\mathcal C$ of [the revised question](https://github.com/OpenRSI-Foundation/physics-commons/issues/11405). Set $\gamma=19$ and use the terminal constant
$$
 b=\frac{Q\theta}{I}\sum_{i=0}^{\infty}
 \left(\log\int_i^{i+1}z^\gamma\,dz-\gamma\int_i^{i+1}\log z\,dz\right).
$$
**The limit exists at every $\lambda>0$.** With $C=\mathcal C(\lambda)$ and $C'_-$ the ordinary left derivative at $\lambda$, it equals
$$
 \boxed{\displaystyle C'_-\left(\log\frac{b C'_-}{32a C}-1\right).}       \tag{1}
$$
In particular the derivative in (1) is finite and strictly positive. We give an equivalent extremum over leading optimal partitions. No uniqueness assumption on those partitions is needed.

We build on Zhang and Cui's [base estimates](https://github.com/DelicateNorman/multicolor-current-budget/blob/5c2dfdcf2af4fc2ed9862cf2f00b6f642d3d181a/proof.md) and [correction note](https://github.com/DelicateNorman/multicolor-current-budget/blob/5c2dfdcf2af4fc2ed9862cf2f00b6f642d3d181a/correction.md). We use their leading variational formula, elementary cell estimates and fixed-number terminal result. Their comparison model already gives the shift and the exponential-model analogue of (1). The proof below establishes the physical reduction at the required accuracy, determines how the infinite optimization transmits the end correction, and treats possible multiple optimizers.

Throughout let $d=2^m$, $N=\lceil e^{\lambda d}\rceil$, $L_m=\lambda-(\log d)/d$ and $A=a^{1/3}$. An unscaled loss is an efficiency difference with the normalization $1/I$ included. A current $J$ is the physical integral divided by $Q$. All mass lengths use $s$, not photon energy. In estimates, constants can depend on a compact positive neighborhood of $\lambda$.

## 1. The weight and the partitions

Put
$$
 g(t,v)=\left[(t-v)^2\int_v^t w(z)\,dz\right]^{1/3},\quad
 x_i=-\log t_i,\quad u_i=(t_i^2/t_{i+1})^{1/3},\quad g_i=g(t_i,t_{i+1}).
$$
Here $v$ in $g$ is a rank endpoint. Voltage will reappear in the physical argument. Write $V(l)=\mathcal C(l)^{1/3}$, the minimum of $\sum_{i\ge0}g_i$ with $x_0=0$, increasing $x_i$ and $\liminf 2^{-i}x_i\ge2l$, as in Theorem 1 of the correction note. Existence is shown below.

We will use
$$
 w(t)\asymp t^{-2},\qquad
 w(t)=a t^{-2}\left(1+O(1/|\log t|)\right)\quad(t\downarrow0).       \tag{2}
$$
Here and below the notation $\asymp$ means bounds in both directions by constant factors. For clarity we justify the rate and the structure of the rearrangement. In this paragraph $u=u(E)$ is the monochromatic maximizer. With $H=(e^E-1)^{-1}$, $F=(e^{(E-u)/\theta}-1)^{-1}$ and $B=u/\theta$, one has
$$
 H=F+B F(1+F),\quad q=E^2(H-F),\quad
 -P_{vv}/q=(1+2F+2/B)/\theta,\quad U'=Qu'/q.
$$
At high energy $B\asymp E$, $F/H=O(1/E)$, $u'=1-\theta+O(1/E)$ by differentiation, and $1-s=E^2 e^{-E}(1+O(1/E))/Q$. Thus $r^2W(1-r)=a(1+O(1/|\log r|))$. Also $q'/q=-1+O(1/E)$ and $u''=O(1/E)$, so $d\log W/dE=2+O(1/E)$ there. For instance differentiate the rational formula
$$
 u'=\frac{(1-\theta)[1+B(1+2F)]-\theta B^2 F(1+F)}{2+B(1+2F)}
$$
using $F'=O(F)$. At the low end $u/E,q/E$ have positive analytic extensions to zero by the nonsingular stationary equation for $u/E$ there. Hence $W(s)$ is $s^{-3/2}$ times a positive analytic function of $\sqrt{s}$ near zero. In the interior it is positive and real analytic. Consequently the superlevel sets at high levels consist of exactly two end intervals. For a small upper rank mass $t$ their lengths are comparable to $t$ at high energy and $t^{4/3}$ at low energy. This follows by inverting the two powers, and the smaller length changes the leading high-end formula only by relative $O(t^{1/3})$. This proves (2). On any remaining compact interior band the derivative has finitely many zeros. The decreasing rearrangement is continuous, strictly decreasing, and cutting at a bounded number of ranks gives a uniformly bounded number of components. These facts use continuity of the range and the absence of positive-measure level sets.

Let $D_1=-\partial_x g(e^{-x},e^{-y})$ and $D_2=\partial_y g(e^{-x},e^{-y})$, evaluated at $(x_i,x_{i+1})$ on level $i$. With $t=t_i,v=t_{i+1},B_i=\int_v^t w$,
$$
 D_1=\frac{g_i}3\left(\frac{2t}{t-v}+\frac{tw(t)}{B_i}\right),\qquad
 D_2=\frac{g_i}3\left(\frac{2v}{t-v}+\frac{vw(v)}{B_i}\right).
$$
In particular
$$
 g_i\asymp(1-v/t)u_i,\qquad D_1\asymp u_i,\quad D_2\asymp u_i.       \tag{3}
$$
For $x_i$ large these formulas give
$$
 g_i=A u_i[1+O(e^{x_i-x_{i+1}}+1/x_i)],\quad
 (D_1,D_2)=\frac{A u_i}{3}\left[(2,1)+O(e^{x_i-x_{i+1}}+1/x_i)\right].    \tag{4}
$$
In (4), errors are absolute inside the brackets. For a pure $a/t^2$ weight the factors for the derivatives are exactly $2+v/t$ and $1+2v/t$.

## 2. Compactness and tail regularity

We need the infinite problem and, with $K$ in any compact positive interval, the finite auxiliary minimum
$$
 F_m(K)=\min\left\{\sum_{i=0}^{m-2}g_i+K\sqrt{N t_{m-1}}\right\}.             \tag{5}
$$
The $x_i$ are nondecreasing and $x_0=0$. Use $M=m-1$ for the terminal index. All bounds below are uniform over minimizers. Finite problems use large $m$.

Both objectives admit bounded trials, for example $x_i=2l(2^i-1)+3i\log 2$ with $l$ the given infinite parameter, or $\lambda$ in (5). Bounded objective implies $u_i\le C_0$ by (3) and the split $v/t\le1/2$ or $v/t>1/2$. Thus $x_{i+1}\le 2x_i+C_1$, so each fixed coordinate is bounded. In the infinite case iterating backwards from the constraint gives $x_i\ge 2l\,2^i-C_1$, enlarging the constant if necessary. In (5) the same argument starts from $x_M\ge\log N-O(1)$ and gives $x_i\ge2\lambda\,2^i-O(1)$. These bounds survive coordinatewise limits. Compactness and nonnegativity of the summands give existence in the relaxed problems. Duplicate coordinates cannot occur in a minimizer. One can delete a zero interval and split any positive one, strictly decreasing the sum by strict concavity of the cube root applied to the two different average weights. The tail indices beyond both edits are unchanged. In (5) the all-zero $x$ vector has unbounded objective. Thus all finite-coordinate stationarity equations apply.

We have $D_2(i-1)=D_1(i)$ at interior indices $i>0$, and $D_2(M-1)=(K/2)\sqrt{Nt_M}$ in (5). Since $u_0\ge1$, (3) gives $u_i\ge c_0 e^{-C_2 i}$, and $\sqrt{Nt_M}\ge c_0 e^{-C_2 M}$ in (5). The identity
$$
 x_{i+1}=2x_i+3\log u_i
$$
now gives $x_i=\sigma\,2^i+O(i+1)$ in the infinite case, where $\sigma=\lim 2^{-i}x_i\ge 2l$. In (5) we have $x_M=\log N+O(M+1)$ and hence $x_i=2\lambda\,2^i+O(i+1)$ by summing backwards. Here $(M+1)2^{i-M}=O(i+1)$.

The infinite constraint is active. Otherwise for large fixed $j$ replace $x_{j+k}$ by $x_{j+k}-\delta(2^k-1)$ for $k\ge0$ with a fixed small $\delta>0$. For $j$ sufficiently large the gaps remain positive and the limiting slope remains admissible. Every $u_i$ from $j$ onward is multiplied by $e^{-\delta/3}$, so (4) strictly reduces the tail, a contradiction.

We obtain exponentially separated masses $t_{i+1}/t_i\le C e^{-c2^i}$ at large $i$. By (4) and stationarity, $2u_i/u_{i-1}=1+O(2^{-i})$. In particular
$$
 c\le 2^i u_i\le C_0,\quad
 \left|\log\frac{2^i u_i}{2^j u_j}\right|\le C_0 2^{-j}\quad (i\ge j\text{ large}),      \tag{6}
$$
also through $M-1$ in the finite problem. This uses the convergent product, and the previously proved uniform bounds at every fixed index. In (5) it follows that $\sqrt{Nt_M}\asymp 2^{-M}$. Define for each infinite minimizer
$$
 z=\tfrac12\lim_{i\to\infty}2^i u_i .
$$
It is positive, bounded above and away from zero, and continuous along coordinatewise convergence of minimizers by (6).

The following more precise version will be useful. For infinite minimizers set $L=l$, and for finite ones set $L=L_m$. Then
$$
 x_i=2L\,2^i+3i\log 2+O(1),\qquad
 z_i=2^i\exp((2L\,2^i-x_i)/3)\asymp1.                               \tag{7}
$$
Indeed, with $d_i^*=x_i-2L\,2^i-3i\log 2$ we have
$$
 d_{i+1}^*=2d_i^*+3\log(2^i u_i)-3\log 2.
$$
The backwards sum is bounded since $2^{-i}d_i^*\to0$ at infinity, or $d_M^*=O(1)$ from the terminal estimate and the definition of $L_m$. This shows also that $z_R$ tends to the limiting partition's $z$ whenever $R\to\infty$, $M-R\to\infty$ in the finite case, and the partitions converge coordinatewise to an infinite minimizer. Indeed (6) then makes $2^i u_i$ uniformly close to $2z$ throughout the tail from $R$ up to its last available index.

## 3. Which leading optimum enters?

Here is a one-sided envelope argument, including the regularity needed when using a moving center. A perturbation from $l$ to $l+h$ is
$$
 x_i(h)=x_i+2^{i+1}h\quad (i\ge j),\qquad x_i(h)=x_i\quad (i<j),          \tag{8}
$$
for a sufficiently large **fixed** $j$. For all the infinite minimizers above, this is admissible for both signs of sufficiently small $h$. The gap and growth bounds give the claim even at the join. The same holds for sequences with (7) and (6)'s two-sided size bounds, whether or not stationary.

The cost of this path is continuously differentiable in $h$ near zero. Indeed $u_i$ does not change for $i\ge j$. The derivative of each such term is $2^{i+1}(-D_1+2D_2)$, bounded by $C_0 2^{-i}$ by the cancellation in (4). These estimates are uniform on the indicated families including the perturbed paths. The one join term has continuous derivative by the continuity of $w$. Thus the path derivatives at $h\to0$ converge to that at the limiting partition under coordinatewise convergence with these bounds. In particular $V$ is locally Lipschitz by two-way comparison. Limits of minimizers at converging parameters are minimizers, by the bounds in Section 2 and lower semicontinuity.

At an infinite minimizer $P$, summing the derivative through index $i-1$ at zero leaves just $2^{i+1}D_2(i-1)$ by stationarity. Letting $i\to\infty$ gives
$$
 S(P)=8Az(P)/3,\qquad V'_-(\lambda)=\max_{P\ {\rm minimizing\ at}\ \lambda} S(P).       \tag{9}
$$
To verify the second equality use a maximizing partition at $\lambda$ (compactness and (6)) in (8) with $h<0$. This bounds the lower limit of the left difference quotients from below by the maximum. Shift minimizers at $\lambda+h$ back to $\lambda$ to bound the upper limit by the slope at any subsequential limit. This proves (9), and all limits from the left attain that maximum. More generally the same conclusion holds for competitors at $\lambda+h$ with excess $o(|h|)$ satisfying the uniform bounds used in (8), since the excess divided by $|h|$ then disappears. We denote the maximizing value of $z$ by $z_*$.

## 4. A moving splice and its finite cost

For $K_m\to K>0$ we claim
$$
 d\,[F_m(K_m)-V(L_m)]\ \longrightarrow\
 \frac{8Az_*}{3}\left[\log\left(\frac{z_*}{2}\left(\frac{3K}{4A}\right)^2\right)-1\right].   \tag{10}
$$
Choose $R=\lfloor 2m/3\rfloor$, keep $x_0,\ldots,x_R$, and let $h=M-R$, $q_*=2^{-h}=2^{R+1}/d$, $s_*=\exp((2L_m2^R-x_R)/3)$. Thus $z_R=2^R s_*$. We use prefixes of either minimizing family, for which $z_R\asymp1$. In the tail replace $g_i$ by $A u_i$. On the actual minimizers the total error is $O(4^{-R})=o(1/d)$ by (4), (6), (7). We next verify the same estimate for the two replacements of the tail.

**Infinite tail.** With $x_R$ fixed, its pure minimum at $L_m$ is $4A s_*$, realized by
$$
 u_{R+k}=2s_*\,2^{-k}\quad (k\ge0).
$$
Indeed $\sum_{k\ge0}2^{-k-1}\log u_{R+k}\ge\log s_*$ by telescoping the boundary constraint. For finite pure cost the positive part of this sum is bounded, so its negative part is finite as well. Apply weighted AM–GM to $u_{R+k}/2^{-k-1}$ with those same weights. The stated trial attains equality. Its $x_i$ satisfy (7) by the recurrence, with the same uniform type of bounds as before.

**Finite tail.** For the pure sum from $R$ through $M-1$ and the last term in (5), optimize without ordering. It is convex in the free $x_i$. Stationarity gives
$$
 u_{R+k}=u\,2^{-k}\quad(0\le k<h),\qquad K_m\sqrt{Nt_M}=\tfrac43 A q_*u .
$$
The total is $2Au(1-q_*/3)$. Iteration yields
$$
 q_* x_M=x_R+3(1-q_*)\log u-3[1-(h+1)q_*]\log2 .
$$
Substituting the terminal relation gives
$$
 \log\frac{u}{2s_*}=\frac{q_*}{3-q_*}
 \left[\log\left(\frac{z_R}{2}\left(\frac{3K_m}{4A}\right)^2\right)
                  +\log N-\lambda d\right].                          \tag{11}
$$
The last two terms in the brackets together are $O(e^{-\lambda d})$. In particular $u/(2s_*)=1+O(q_*)$. The $x_i$ differ from the infinite pure construction by at most $C_0\,2^{i-R}q_*$ through $M$, hence by $O(1)$. Both constructions have large positive gaps for $i\ge R$, are admissible, and satisfy the same size and separation bounds used for the $O(4^{-R})$ error. These tail replacements do not change any earlier term.

The finite minus infinite pure cost, multiplied by $d$, is therefore, uniformly,
$$
 \frac{8Az_R}{3}\left[\log\left(\frac{z_R}{2}
               \left(\frac{3K_m}{4A}\right)^2\right)-1\right]+o(1).      \tag{12}
$$
The remainder uses $d s_*q_*^2=O(q_*)$. At a minimizing prefix for either problem its actual remaining cost differs from its corresponding pure minimum by $O(4^{-R})$, by testing the pure replacement in one direction and the actual minimizer in the other. Thus (12) evaluated on an infinite minimizer bounds the scaled difference from above, and evaluated on a finite minimizer bounds it from below, up to $o(1)$.

For the former prefixes, $z_R\to z_*$ by (7)–(9). For the latter, extend by the infinite pure tail. The two comparison bounds just proved show that the extension has cost at most $V(L_m)+O(1/d)$, which is $V(L_m)+o(\lambda-L_m)$. It obeys the uniform bounds in (8). Any cluster point minimizes at $\lambda$ and has slope $8Az_*/3$ by the last assertion of Section 3. Applying (7) to the finite partitions up to $M$ now gives $z_R\to z_*$ again. This proves (10). In particular the logarithmic displacement of the center is important even when considering a possible corner of the value function.

## 5. Uniform estimates in spectral mass

We give details to make the accuracy of replacing physical cells by the partition problem explicit. Write $\mathscr L(s,v)=Q[P(E,u)-P(E,v)]/(I q(E))$ for the density of efficiency loss in mass at voltage $v$. Use $\rho=\min(s,1-s)$ and let $H_s=\sqrt{s}$ on the low half and 1 on the high half. The following estimates hold with uniform constants.

* For all allowed voltages, $\mathscr L\ge c H_s\min\{((v-U)/H_s)^2,1\}$. For $|v-U|\le\delta H_s$ with small $\delta$, $j/q=1+O(\delta)$ and $\mathscr L=\tfrac12\mathscr L_{vv}(s,U)(v-U)^2[1+O(\delta)]$. Unused light costs $QU/I\ge cH_s$ per unit mass.
* On a cell of width $h$ with minimum end distance $\rho_0>0$ and $h/\rho_0$ small, the least loss and the midpoint-voltage loss both equal
$$
 h^2\int_{\rm cell}W(s)\,ds\, [1+O(h/\rho_0)].                        \tag{13}
$$
The midpoint voltage is allowed. Growing such a cell from either fixed edge, the normalized current at that voltage is $h[1+O(h/\rho_0)]$ with derivative $1+O(h/\rho_0)$ in $h$.
* On a half, with the cell extending in end distance from $r$ to $r+h$, its loss is at least $ch^3/(r+h)^\alpha$, where $\alpha=3/2$ at low and 2 at high energy. At the voltage of the monochromatic optimum at the lower photon edge, called the endpoint rule, it is at most $C_0h^3/(r+h)^\alpha$. Every cell has $J\le C_0h$, and the endpoint rule gives $J\ge h$.

Here is a verification. For the first estimate use strict concavity and the local normalized curvature, comparable to $1/H_s$. Near zero the rescaled functions are smooth in $v/E$ about an optimum separated from 1. At high energy bounded displacements from $U$ multiply $F$ by bounded factors, and derivatives of order up to three of normalized power in voltage, starting at order two, stay bounded. Also $|\partial_v(j/q)|\le C_0/H_s$ in the same neighborhoods. The inverse mass map and the expansions in Section 1 give $U'\asymp H_s/\rho$, $|U''/U'|+|(\log \mathscr L_{vv}(s,U(s)))'|\le C_0/\rho$ away from the ends, with the same bound as one approaches them. Thus on the small cell the quadratic approximation is uniform between the extreme optimal voltages. They are admissible because $E-u$ is bounded below by a constant times $H_s$. The best constant lies between them by concavity. Integrating the variance of the linear part of $U$ gives $h^3 U'^2/12$ at the midpoint, with relative error $O(h/\rho_0)$, also for the best constant by the double-integral formula for variance. This gives (13) and the factor $1/24$. Differentiating the current integral adds a voltage term bounded by $C_0 h/\rho_0$ to the moving-edge term.

For the last estimates see the base note, pages 6–8. In brief, the two outside quarters have separated $U$ values by at least $ch/(r+h)^{1/2}$ or $ch/(r+h)$, respectively. The lower loss estimate on a quarter gives the bound. At low energy for $v\le U$ use $\mathscr L\le C_0(v-U)^2/\sqrt{s}$ and integrate. At high energy the endpoint rule gives quadratic cost for small relative width, otherwise integrate $C_0\log((r+h)/\rho)$ using the linear bound on loss to the left of $U$. The current bounds follow from $E^2H/q\le C_0$ and monotonicity in voltage. The lower loss bounds apply on subintervals with the same voltage. In particular even a cell crossing the midpoint costs at least $ch^3$.

## 6. From arbitrary wiring to the lower bound

Take designs approaching the infimum to within $o(1/d)$ in scaled loss, with unscaled loss $\Delta$. We use $N^2\Delta\to\mathcal C(\lambda)$ from Theorem 1 of the correction note. Combine identical currents. Order the normalized currents decreasingly as $J_i$, $0\le i\le M$, appending zeros if needed. Write $y_i=NJ_i$ and $p_i$ for the actual count at that level divided by $N$, so $\sum p_i\le1$. The highest-energy cell has width $O(N^{-2})$ by Section 5, so $J_M=O(N^{-2})$, also if padded.

For this paragraph work with the actual cells. Let $\rho_*=N^{-1-1/20}$ and $\epsilon=N^{-1/20}$. Ignore unused light and all cells touching $\rho\le\rho_*$. These have total mass $O(\rho_*)$. Indeed the unused mass is $O(N^{-4/3})$, and a straddling cell with $h>\rho_*$ would cost at least $c h^{3-\alpha}$, impossible by the choice of $\rho_*$. All widths are $O(N^{-2/3})$ so cells at the ends stay within the corresponding half. For cells still under consideration $h\ge\rho_0$ is likewise impossible, and
$$
 h/\rho_0=O(N^{-2/3}\rho_*^{-1/2})=o(\epsilon)
$$
by the same estimates, with an even smaller bound near high energy. Now ignore any remaining cell on which $|v-U|>\epsilon H_s$ somewhere. The variation of $U$ is $o(\epsilon)H_s$ and the values of $H_s$ are comparable on that cell. Such cells together have mass $O(N^{-2}\epsilon^{-2}\rho_*^{-1/2})=o(\rho_*)$ by Section 5. On every retained cell $J_i/h=1+O(\epsilon)$.

Let $\ell_i$ be the total retained width at rank $i$. Form the rank partition by $t_0=1,\ t_{i+1}=t_i-\ell_i$ for $i<M$ only. Thus
$$
 0<t_M\le (1+O(\epsilon))y_M p_M+O(\rho_*)=O(N^{-1}).                 \tag{14}
$$
Give the omitted regions and all terminal cells weight zero in the sorting comparison. From (13), the scaled loss on the retained **nonterminal** cells is at least
$$
 (1-O(\epsilon))\sum_{i<M}y_i^2 B_i
 \ \ge\ (1-O(\epsilon))\sum_{i<M}g_i^3/p_i^2 .                          \tag{15}
$$
Indeed the smallest possible integral of the assigned squared currents against $W$ pairs smallest currents with largest $W$. This follows by integrating superlevel intersections, or by truncating $W$ first. Then use $\ell_i\le (1+O(\epsilon))p_i y_i$. Zero-length terms vanish including $0/0$. No contiguity by current was assumed.

Write $G=\sum_{i<M}g_i$. Hölder gives $G\le(1+O(\epsilon))(N^2\Delta)^{1/3}$. As in Section 2, $x_{i+1}\le2x_i+C_1$ and $x_M\ge\log N-O(1)$. Every diagonal limit is admissible for the relaxed leading problem at $\lambda$ and minimizes it by lower semicontinuity. Its constraint is active. For $i\ge j$ we have
$$
 2^{-i}x_i\le2^{-j}(x_j+C_1).
$$
Pass to the limit along a converging subsequence with $j$ fixed, then let $j\to\infty$. Together with the backwards bound from $M$ this gives $x_M\sim\log N$ and $x_{M-1}\sim(\log N)/2$ on every such subsequence. Hence
$$
 t_M=N^{-1+o(1)},\qquad \ell_{M-1}=N^{-1/2+o(1)} .
$$
In particular $\rho_*/t_M=o(1/d)$, (14) forces a genuine last level, and $y_{M-1}\ge N^{-1/2+o(1)}$.

For each **fixed** $k$, all the first $k$ cells counted from the high-energy end have width $O_k(N^{-2})$. This follows inductively from the bound $ch^3/(r+h)^2$, separating $h>r$ from $h\le r$. There are enough such cells since the maximum width tends to zero and the unused mass vanishes. Their currents are at most $O_k(N^{-2})$, so all must belong to the last level by the preceding separation. Proposition 2 of the correction note applies with the free inner edge. Its contribution is disjoint from (15). For any fixed $0<b'<b$, first take $k$ with $b_k>b'$, then $m$ sufficiently large. Using (14), $N^2J_M=O(1)$ and (15) we get
$$
 N^2\Delta\ge\sum_{i<M}g_i^3/p_i^2+b'Nt_M/p_M-o(1/d).
$$
In particular no uniform version of Proposition 2 for $k$ growing with $m$ is needed.

Put $H=V(L_m)$, and define $K_m(\beta)=2\sqrt{2\beta}/(3\sqrt H)$. Add $2H^3(\sum p_i-1)\le0$ on the right, then minimize each count fraction freely. The ordinary terms give $3H^2g_i$, the terminal one $2\sqrt{2b'H^3 Nt_M}$. We conclude
$$
 N^2D(N,m)\ge3H^2 F_m(K_m(b'))-2H^3-o(1/d).                            \tag{16}
$$

## 7. Recovery with exact matching and integer counts

Fix $b''>b$, and take a minimizer in (5) for $K_m(b'')$. By (6), (7) and (10), $\sqrt{Nt_M}\asymp1/d$ and $G=H+O(1/d)$. With $\ell_i=t_i-t_{i+1}$ for $i<M$ take the trial fractions and scaled currents
$$
 p=p_M=\sqrt{\frac{b''Nt_M}{2H^3}}\asymp 1/d,\quad
 p_i=(1-p)\frac{g_i}{G},\quad y_i=\ell_i/p_i\quad (i<M),\qquad y_M=t_M/p .
$$
The target scaled cost is
$$
 \frac{G^3}{(1-p)^2}+\frac{b''Nt_M}{p}
 =3H^2 F_m(K_m(b''))-2H^3+O(1/d^2),                                    \tag{17}
$$
since $3H^2 K_m(b'')\sqrt{Nt_M}=4H^3p$. Use currents $J_i=(1+d^{-2})y_i/N$ before one small central adjustment. This leaves a count margin of order $N/d^2$, while changing the target cost by only $O(d^{-2})$.

Prescribe the rank intervals by decreasing rearrangement of $W$ as in Section 1. The mass $t_i$ with the highest weights forms two end intervals for all $i\ge i_0$, with a fixed sufficiently large $i_0$. Their inner frontiers are at distances comparable to $t_i$ and $t_i^{4/3}$ from the respective ends. The complement for $i=i_0$ lies in a fixed compact interior interval and consists of a uniformly bounded number of pieces after subdivision into ranks. For $i_0\le i<M$, $g_i\asymp2^{-i}$ and $y_i\asymp2^i t_i$. Also $J_M\asymp1/(N^2d)$. Consequently
$$
 \max_{i_0\le i<M}\frac{J_i}{t_{i+1}^{4/3}}\le N^{-1/6+o(1)},\qquad
 \frac{J_M}{t_M^{4/3}}=N^{-2/3+o(1)} .                                 \tag{18}
$$
Indeed (7) gives $\log(J_i/t_{i+1}^{4/3})=-\log N+(10/3)L_m2^i+O(m)$ with the largest main term at $M-1$. Below, $O(N^{-c})$ denotes a bound for some fixed $c>0$, which can be decreased a finite number of times.

**Terminal cells.** Start at the high-energy end with a fixed large $k$ cells at $J_M$ from the recovery in Proposition 2. Specifically, on the successive cells $j=0,\ldots,k-1$ use
$$
 U(1-J_M)-\theta\log\int_j^{j+1} z^\gamma dz .
$$
The edges at distances $(j+o(1))J_M$ follow by continuity from the current integral with $j(E,v)/q(E)\to1$ on bounded scaled distances (here $j$ in $j(E,v)$ is the spectral current). The voltages are admissible since $E-u(E)\to\infty$ at that end. The cost is $(b_k+o(1))J_M$. Continue with the endpoint rule to the prescribed high frontier for $t_M$, stopping at the first crossing. The exact width for current $J_M$ exists by continuity and lies in $[J_M/C_0,J_M]$ by Section 5. The additional cost is at most $C_0 J_M/k$ by summing the high-end bound, starting at distance at least $kJ_M/2$ for large $m$. The constant is independent of $k$. Thus for $k$ large enough, followed by $m$ large enough, the high-end cost is at most $b''J_M$.

At low energy discard mass $N^{-4}$, of loss $O(N^{-6})$, then use the endpoint rule at $J_M$ up to the low frontier for $t_M$. Summing the low-end bound gives $O(J_M^{3/2})$ in loss. Both end overshoots are at most $J_M$. The combined terminal count is
$$
 t_M/J_M+O(k+\log N).
$$
In fact each endpoint-rule cell with $h\ll r$ satisfies $J_M/h=1+O(h/r)$ by Section 5, so the errors in counting sum harmonically, using $h\ge J_M/C_0$. The remaining initial cells give $O(k+1)$ error. The discarded mass changes the estimate by $o(1)$.

**Other tail cells.** In decreasing index order from $M-1$ to $i_0$, march from each end toward the center until first reaching the frontier for $t_i$, using the midpoint voltage and exactly $J_i$. By (18) even the smaller starting end distance greatly exceeds $J_i$. The local inverse in Section 5 gives widths $J_i(1+O(N^{-c}))$. Each frontier is displaced by at most $2J_i$. These displacements are small relative to both adjacent end distances, so the construction is well defined by induction. In detail, the ratios of successive prescribed distances are bounded away from one by (7) and the end asymptotics, choosing $i_0$ large. Both distances bounding a piece change by relative $O(N^{-c})$. Thus each length and each integral of $W$ on the piece changes by at most that relative order as well. For the latter use $W\asymp r^{-\alpha}$ and the lower bound on the integral from a fixed relative neighborhood of the smaller distance. By (13) the resulting scaled cost for rank $i$ is
$$
 (1+d^{-2})^2 y_i^2 B_i(1+O(N^{-c})).
$$
The count for the rank is $(\ell_i/J_i)(1+O(N^{-c}))$. These estimates are uniform.

**Closing the center.** All remaining labels have $y_i$ bounded above and away from zero since $\ell_i/g_i$ is the inverse cube root of the average weight on a compact band. Use the actual two end joins and partition the intervening interval by the prescribed interior cuts, clipping them to this interval and extending the outer pieces if needed. All changes of the finitely many cut positions are $O(1/N)$. For each resulting piece of label $i$ and length $l$ use $\lfloor l/J_i\rfloor$ cells, skipping zero counts. From the actual left join use the midpoint rule successively with the exact currents $\tau J_i$ for a **common** $\tau$ on these central labels. They are disjoint as labels from the previous tail construction. In a fixed compact neighborhood each width is $\tau J_i+O(N^{-2})$, continuous in $\tau$. The sum is $\tau$ times the actual central length plus $O(1/N)$ uniformly near 1, including the rounding error. This follows also for partial sums up to piece ends, so the construction stays in the compact neighborhood for $|\tau-1|\le C_2/N$ with any fixed $C_2$ and large $N$. The central length is bounded below. Bracketing with sufficiently large $C_2$ and using continuity gives exact closure with $\tau=1+O(1/N)$. All cuts have moved by only $O(1/N)$ in total, including skipped pieces. With bounded weights this gives $O(1/N)$ additive error in scaled central cost relative to $(1+d^{-2})^2\sum_{i<i_0}y_i^2 B_i$.

There are at most $N/(1+d^{-2})+O(N^{1-c}+k+\log N)\le N$ cells in all. Positive currents are exactly matched on each label, including labels used on disconnected bands. All spectral intervals meet, the lowest edge is positive, and the last interval extends to infinity. Since $G^3/(1-p)^2$ is bounded, (17) and the cost estimates imply
$$
 N^2D(N,m)\le3H^2F_m(K_m(b''))-2H^3+o(1/d).                               \tag{19}
$$

## 8. Limit

Subtract $H^3=\mathcal C(L_m)$ in (16) and (19) and multiply by $d$. Apply (10) with $K=2\sqrt{2\beta}/(3\sqrt{V(\lambda)})$, then take $b'\uparrow b$ and $b''\downarrow b$. With $V=V(\lambda)$ the common limit is
$$
 8V^2Az_*\left[\log\left(\frac{bz_*}{4VA^2}\right)-1\right].
$$
Equation (9) gives $C'_-=8V^2Az_*$, proving (1). The expression reduces to the comparison model's correction $2C[\log(b/(16a))-1]$ when substituting that model's $C=64a e^{2\lambda}$. The actual formula uses the full leading variational problem at the specified $\lambda$.

The companion arithmetic checks test constants, the finite splice algebra and this model specialization. The existence and value for the physical converter follow from the argument above.
