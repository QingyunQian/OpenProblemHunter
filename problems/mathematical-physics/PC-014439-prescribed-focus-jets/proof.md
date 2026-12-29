# Prescribing the regularized action and all focus transition jets

**Criterion.** In the smooth category, admissibility of complete data suffices for closed-form global Hamiltonians on a concretely specified symplectic quotient. For partial data the condition is completion to admissible data. The construction takes any such completion. In particular **every** admissible collection of real heights and integer twisting indices of a simple system can be used simultaneously. The Hamiltonians are
$$
                       J=t,\qquad H=y .
$$
All the input dependence is in equations and a two-form on the presented space. For arbitrary formal data these use explicit smooth convergent series. There is no claim of finite algebraic equations for a manifold encoding arbitrary infinite data, or of polynomial Hamiltonians on a preassigned toric variety.

This extends the marked-polygon construction in [PC-14440](https://github.com/OpenRSI-Foundation/physics-commons/issues/13701) ([pinned construction](https://github.com/QingyunQian/OpenProblemHunter/tree/b0e1ee533146db3742953823c37234b74f711973/problems/mathematical-physics/PC-014440-hopf-polygon)). The additional problem is to prescribe the *entire* smooth regularization left after the logarithms are removed, without losing positivity or changing the heights or boundaries. Merely choosing focus coordinates does not do that. I give the quotient and the additional construction here.

## 1. Data convention

Use [Palmer, Pelayo and Tang, Eqs. (2.5)–(2.9), Lemma 2.15 and the complete invariant](https://arxiv.org/pdf/1909.03501). Choose the upward representative, with zero wall index below the first mark on each vertical line. As usual the upper boundary unfolds locally at $t=T$ by adding $k(t-T)_+$ for the total number $k$ of pinches on the wall, and is then straight or Delzant. This is the fake or hidden corner condition. Write the polygon sections as $[l(t),u(t)]$. At one mark of multiplicity $m$ and polygon ordinate $h$, number its pinches in the positive cyclic order, starting with 0. Denote the prescribed full action series by $\widetilde s_j$ and transition series by $g_{ij}$. Their consistency gives
$$
 g_{00}=Y,\quad g_{ik}(X,Y)=g_{jk}(X,g_{ij}(X,Y)),\quad
 \widetilde s_i(X,Y)=\widetilde s_j(X,g_{ij}(X,Y)).
$$
Here $g_{ii}=Y$ for every $i$, the vertical slopes are positive and the action constant is $2\pi h$. Use full lifts in the chosen polygon frame, including twist, rather than reducing the horizontal coefficient modulo $2\pi$. The paper's complete invariant incorporates the twist into this coefficient. See also [the twisting-index treatment](https://arxiv.org/abs/2309.16614).

Use $s=t-T$ and $r=y-Y_*$ at this mark. The number $Y_*$ is chosen below. Choose smooth functions $G_j(s,r)$ realizing $g_{0j}$ at the origin, with $G_0=r$, and a function $S_*(s,r)$ realizing $\widetilde s_0$. Work close enough to have $G_{j,r}>0$. Here and below a smooth realization of formal homogeneous terms $P_n$ is explicit. Keep the terms of degree at most one and sum
$$
              \sum_{n\ge2} P_n(s,r)\,\eta((s,r)/b_n)
$$
where $\eta$ equals one on the half unit ball and zero outside the unit ball. Take the first dyadic $b_n\le2^{-n}$ for which the sup norms of derivatives of orders $0$ through $n-1$ of that term are at most $2^{-n}$. This is possible by scaling, with each such bound proportional to $b_n^{n-j}$ for order $j$. Equivalently use any upper bounds for the corresponding fixed unit-scale derivatives. The series converges in every smooth norm on compact sets and has exactly the specified derivatives at zero. Smooth steps throughout can be made from $b(x)=e^{-1/x}$ for $x>0$, zero otherwise, by using $b(x)/(b(x)+b(1-x))$.

## 2. One global set of constraints

For each wall choose a disjoint small $t$ interval with a common smooth nonnegative profile $a(t)$ for its pinches, equal to a constant $a>0$ close to $T$, zero outside the interval. The constant may be arbitrarily small. Use $a_j$ and $s_j=t-T_j$ to include all walls. Let
$$
 d_j(t)=(\sqrt{s_j^2+a_j^2}-|s_j|)/2 .
$$
Use $l(t)\le y\le u(t)-\sum d_j(t)$, two $2\pi$-angles $\psi,\theta$, and complex pairs $p_j,q_j$ for the individual pinches. Impose
$$
 \frac{|p_j|^2-|q_j|^2}{2}=s_j,\qquad p_jq_j=Z_j(t,y,\theta).
 \tag{1}
$$
The circle for each pair rotates $p_j,q_j$ with weights $+1,-1$ and subtracts its angle from $\psi$. Divide by all these circles. Restrict and descend
$$
 dt\wedge d\psi+d(B\,d\theta)+\sum_j(\omega_{\mathbb C}(p_j)+\omega_{\mathbb C}(q_j)),\qquad
 \omega_{\mathbb C}=d\Re z\wedge d\Im z .
 \tag{2}
$$
Contraction with the circle generators vanishes on (1) by the real constraints. The only additional identifications are the explicit facet collapses in §4. This is one presentation of the entire space.

Here are formulas for the products $Z_j$. For each wall use disjoint small angular arcs, one per pinch, leaving an unused open arc. Place the centers $\theta_j$ in the required cyclic order for each fiber. Let $P_j(\theta)$ be a nondecreasing degree-one angle lift, constant modulo $2\pi$ at zero off its arc, and strictly increasing where $0<P_j<2\pi$ in the arc. Take it linear with positive slope near $P_j(\theta_j)=\pi$. Such a lift is obtained with a smooth step having an affine middle. For instance integrate a nonnegative even bump on the arc that is constant positive in the middle and normalize its integral to $2\pi$.

Use steps $R_j(t,y)$ in $y$, increasing from 0 below a small strip about $Y_*$ to 1 above it. For small $|s|$ take $R_j=A(G_j(s,r)/a)$ in that strip, with $A$ nondecreasing, zero below $-1$, one above 1 and equal to $(1+v)/2$ near argument $v=0$. Since $G_{j,r}>0$, for all sufficiently small $a$ and $|s|$ this extends by constants at both strip edges. Interpolate by a convex combination using a smooth $t$ cutoff to a fixed step in the strip away from $s=0$, keeping $R_{j,y}\ge0$. The strips of distinct marks on a wall are disjoint and interior over the profile support.

Define
$$
 w_j=1-R_j+R_j e^{iP_j},\qquad Z_j=-a_j(t)\,\kappa(w_j).
$$
The fixed plane diffeomorphism $\kappa$ equals the identity outside a small disk about zero. Near zero write $w=1-R+Re^{iP}$ in the inverse coordinates centered at $(1/2,\pi)$ and use
$$
 \kappa(w)=(1-2R)+i(\pi-P)/2 .
$$
These inverse coordinates are explicit: $R=|w-1|^2/[2(1-\Re w)]$ and $P$ is the argument of $1+(w-1)/R$ near $\pi$. The local formula has derivative the identity at zero. Multiply its difference from $w$ by a smooth radial cutoff equal to one near zero and supported in a sufficiently small disk. The difference is $O(|w|^2)$ with derivative $O(|w|)$, so the derivative of the cut-off difference has norm less than $1/2$ by shrinking the disk. This gives a global orientation-preserving diffeomorphism by the Lipschitz bound and agreement with the identity outside. In particular it fixes the unit circle.

The reduced contribution of a pair at fixed $t$ away from its zero is
$$
 \frac{d\Re Z_j\wedge d\Im Z_j}{2\sqrt{s_j^2+|Z_j|^2}}.
 \tag{3}
$$
This follows by fixing one nonzero entry positive real in (1) and differentiating the polar primitive of the other. Its coefficient in $dy\wedge d\theta$ is nonnegative because the Jacobian before $\kappa$ is $R_{j,y}P_j' R_j(1-\cos P_j)$. It is strictly positive near an active zero, away from the zero itself.

Initially use
$$
 B_0=y-\sum_j (y-Y_{*j})\,\chi_j(t,y,\theta)
$$
with smooth product cutoffs, equal to one near each center, supported in small disjoint boxes of strict Jacobian positivity. Take the vertical factors nonincreasing in $|y-Y_{*j}|$. Thus $B_{0,y}\ge0$ and vanishes only where (3) is strictly positive or at the center. In the unused arc $B_0=y$. At each mark $B_0=y$ on the level $t=T,y=Y_*$.

## 3. Exact normal forms

The real-entry gauges give local interior coordinates $t,y,\theta,\psi$ whenever no pair vanishes, with $|p_j|^2,|q_j|^2=\sqrt{s_j^2+|Z_j|^2}\pm s_j$. By (3) the form is symplectic there and $t,y$ commute. At a pinch precisely one pair vanishes. Fix all other pairs in real-entry gauges and set $\psi=0$ using the remaining circle. This is a free quotient. Near this point
$$
 Z_j=G_j(s,r)+i a(P_j-\pi)/2 .
$$
These and the real constraint express $t,y,\theta$ smoothly in terms of $p_j,q_j$, by $G_{j,r}>0$. In this box $B_0=Y_*$ is constant, and the other products on the wall equal $-a$ because their angular arcs are disjoint. Their forms vanish on the slice as their entries depend only on $t$. Other walls are inactive. Thus the form is exactly the standard pair form near the center, and the oriented Eliasson maps are
$$
 E_j(t,y)=(s,G_j(s,r))=((|p_j|^2-|q_j|^2)/2,\Re(p_jq_j)).
$$
Indeed with $z_i=x_i+i\xi_i$ the unitary substitution $p=-i(z_1-i z_2)/\sqrt2$, $q=(z_1+i z_2)/\sqrt2$ gives $(x_1\xi_2-x_2\xi_1,x_1\xi_1+x_2\xi_2)$. The increasing $\theta$ direction agrees with the reduced positive $H$ flow for $\iota_{X_H}\omega=-dH$. Consequently the cyclic order is as chosen and all transition jets are exactly $g_{ij}$ by composition.

## 4. Boundary and height normalization

At the bottom the products are real, $B_0=y$, and the action coordinates are $(t,y)$ with the real-entry angles. At the top, use $p_j$ real for $s_j>0$, $q_j$ real for $s_j<0$. The Hopf primitives there are $d_j(t)\,dP_j$. Across an active wall take $q_j$ real on both sides, so the coefficient becomes $D_j=d_j+(s_j)_+$ for its pairs. In either case, with $D_j$ denoting the coefficients actually in use, a smooth action-angle frame on the collar is
$$
 (t,\ y+\sum D_j),\qquad
 (\psi+\sum D'_j(P_j-\theta),\ \theta).
$$
The angle differences use degree-one lifts. Direct differentiation gives (2) on the collar. Changes of gauge give the integral shear and its dual angle transformation up to constant rotations. Thus the boundary in these actions is the prescribed one, unfolded by the total shear across a wall.

At each boundary point collapse the circle of each incident facet, generated in the dual angles by its primitive inward action normal. The smooth coordinates are the polar ones: take those normals as rows of a unimodular matrix completed if necessary, apply this matrix to actions and the inverse transpose to angles, translate each vanishing affine action to a nonnegative defining coordinate $\rho$, and replace $(\rho,\varphi)$ by $\sqrt{2\rho}\,e^{i\varphi}$. The smooth area form is the canonical one since $d\rho\wedge d\varphi$ is the polar area form. Changes of complement rotate the polar variable by a smooth angle and shear the remaining action by a multiple of its squared radius. Thus only elliptic singularities are added, with $t,y$ smooth and invertibly related to the collar actions. Vertical end facets occur away from all supports.

The resulting space is connected by the interior description and closure. It is Hausdorff and $t$ proper since over each compact interval the constraints give a closed bounded parameter space with compact angles, and the boundary identifications are closed in the displayed frames, with all incident circles included at corners. The residual $\psi$ action is effective with period $2\pi$. For locally finite data on unbounded polygons, take representatives in which all but finitely many inactive pairs have their nonzero entry positive real, and use finite-support circle changes. On a compact interval eliminate all inactive entries in this gauge. They contribute zero to the form. This defines the same finite-coordinate topology and smooth structure independently of retaining extra inactive entries.

The second action in the off-wall gauges is the angular average
$$
 I_0=\frac1{2\pi}\int_0^{2\pi}\left[
 B_0+\sum_j\frac{\Im(\bar Z_j\,\partial_\theta Z_j)}
 {2(\sqrt{s_j^2+|Z_j|^2}+|s_j|)}
 \right] d\theta . \tag{4}
$$
It is the primitive integral on the loop at fixed $t,y,\psi$ going once around $\theta$, a second integral cycle besides the residual circle. Its vertical derivative is the positive reduced density averaged in $\theta$. Each pair's integrand is bounded by $|\partial_\theta Z_j|/2$, giving continuous extension. At a regular height on a wall the gauge switch changes the action on the right by $s_j$ times the winding of $Z_j$, zero below its mark and one above. The top average adds $\sum d_j$ and the bottom adds zero, giving exactly the polygon.

For a mark of multiplicity $m$, with $b$ individual pinches strictly below it on that wall, let $c_*$ be the angular average of the single-pair integrand of (4) at $s=0,R=1/2,a=1$. This fixed number is independent of the angular parametrization, by change of variable to $P$. It is between 0 and $1/2$ by the nonnegative Jacobian and the completed integral. Use
$$
              Y_*=h-a(b/2+mc_*).
$$
The lower steps give $a/2$ each and the higher steps zero. Thus $I_0(T,Y_*)=h$. For sufficiently small $a$ these centers have disjoint strips at distinct marks as required. All the preceding choices are compatible with further shrinking $a$ and re-centering the strips.

## 5. The adjustable finite part

On the **right** of a wall define
$$
 S_0(s,r)=2\pi I_0(T+s,Y_*+r)
           -\sum_{j\ {\rm at\ this\ mark}} K_+(s+iG_j(s,r)),
 \qquad K_+(c)=-\Im(c\log_+c-c).
$$
Here $\log_+$ is cut on the positive imaginary axis and real on the positive real axis. By Lemma 2.15 of the cited non-simple classification this expression has a smooth germ across the wall, with the prescribed wall-index correction on the left as in their Eq. (2.7). Its value at the center is $2\pi h$. In particular one can compute its jet entirely by right limits of the explicit integral (4).

The essential flexibility is
$$
 \partial_r S_0(0,0)=
             \left(\sum_j G_{j,r}(0,0)\right)\log a+O(1)
                       \quad(a\downarrow0) . \tag{5}
$$
Here the sum is over this mark. To prove it take the vertical derivative at $r=0$ and let $s\downarrow0$ at each fixed $a$. On a fixed angular subarc about each center the exact product in §3 applies once $s$ is small enough. Set $v=a(P_j-\pi)/2$ so its limits are $\pm c a$ for a fixed $c>0$. The contribution from (3) to $\partial_r(2\pi I_0)$ on this subarc is
$$
 \int_{-ca}^{ca}\frac{G_{j,r}\,dv}{2\sqrt{s^2+G_j^2+v^2}}
 =G_{j,r}\operatorname{arsinh}(ca/\sqrt{s^2+G_j^2}) .
$$
The derivative of $K_+$ is $-G_{j,r}\log\sqrt{s^2+G_j^2}$. Subtraction therefore leaves $G_{j,r}(0,0)\log(2ca)$. Off these subarcs, for the same limiting calculation $|Z_j|$ is bounded below by a fixed multiple of $a$, $\partial_rZ_j=O(1)$ and $\partial_\theta Z_j=O(a)$. Other marks have vertically constant steps here. The contribution from $B_{0,y}$ at $r=0$ is bounded independently of $a$. This proves (5).

All prescribed vertical slopes are positive. Thus one common sufficiently small $a$ at each wall makes the finite part strictly *smaller in vertical derivative* than every corresponding target there. The correction germ
$$
                  L=(S_*-S_0)/(2\pi)
$$
has value zero and **positive** vertical derivative at the origin. Only the jet of $L$ is needed, so the smooth series prescription of §1 applied to its right-limit jet is equivalent to using the germ directly.

## 6. Write the prescribed action into the global form

Take a nonnegative angular bump $Q$ in the unused arc, of average one. There $B_{0,y}=1$. A localized version of $L$ with arbitrarily small negative vertical derivative suffices. Choose a fixed compact vertical cutoff $\zeta$ in the mark strip, equal to one near zero. Use smaller nonnegative cutoffs $\tau(s),\xi(v)$, equal to one at and near zero, bounded by one, with product support where $L_r>0$. Define
$$
 L_c(s,r)=\tau(s)\zeta(r)
 \left[L(s,0)+\int_0^r \xi(v)L_r(s,v)\,dv\right].
$$
It agrees with $L$ near zero and is supported inside the strip and wall interval. When differentiated vertically the integral endpoint term is nonnegative. The bracket has norm at most $\sup_{\operatorname{supp}\tau}|L(s,0)|+2\epsilon\sup |L_r|$ if $\xi$ is supported in $[-\epsilon,\epsilon]$. Shrinking both small cutoffs makes the product of this bound with $\|\zeta'\|_\infty\|Q\|_\infty$ less than $1/2$. Consequently
$$
                 B=B_0+\sum_{\rm marks}Q(\theta)L_c(s,r)
$$
preserves strict positivity of the reduced form on the correction supports. These supports are disjoint in the $(t,y)$ band, and the correction is absent near every pinch and boundary. There are no changes to the normal forms or singularities.

The action (4) now increases by precisely $L_c$. It has the same heights because $L_c(0,0)=0$, and the same shear discontinuities because the correction is smooth. In the reference chart the regularized action has jet $\widetilde s_0$ by construction. In every other chart it has the prescribed jet by the transition cocycle in §1. This includes arbitrary compatible horizontal twist coefficients. The equations give the entire system at once, with no choice of symplectic identifications between separately manufactured singular pieces. The auxiliary integrals and smooth series specify the space and its form. Evaluating the two Hamiltonians requires only the two global coordinate projections.

## Conclusion and checks

The usual admissibility restrictions are necessary by the semitoric classification. The prescription above shows sufficiency in the stated concrete smooth category. Unlike the polygon-only problem, even a multiple pinched fiber can be assigned its compatible transition and action series. The [earlier explicit families](https://arxiv.org/abs/2307.10670) and the classification are background. The finite-part adjustment (5) and the positive extension in §6 are what permit independent action prescription here.

[verify.py](verify.py) checks the linear normal forms, logarithmic finite-part scaling and nontrivial three-chart action transport. The existence and smoothness proofs are analytic.
