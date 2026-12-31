# PC-91069 · A second-order pole bound for the speed differential squared of a balanced sliding knot

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a sliding Hookean knot balance the mean stress of one oscillation mode?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091069/)

**Partial result**

For a nonplanar analytic loop parametrized meromorphically on a compact Riemann surface, balance forces at least one position pole where $dC\cdot dC$ has pole order at most two. At that pole the principal part of the position is confined to one complex null line. This excludes a family of rational trefoils with six isotropic poles, rational speed, and no finite trigonometric reparametrization.

A partial exclusion. General analytic knots and meromorphic curves passing the local tests remain open. The new examples pass the isotropic leading-vector test of #12437. Their speed differential squared has pole order 36 at all six position poles.

## 1. Statement and scope

Use the two balance equations of PC-91069. Suppose a regular analytic parametrization of the nonplanar closed curve extends meromorphically to a connected compact Riemann surface containing the parameter circle as a real oval.

**Theorem.** If a nonzero balanced mode exists, then there is a pole of $C$ at which the quadratic differential
$$
                       dC\cdot dC
$$
has pole order at most two, including the possibility of being holomorphic. At that pole the principal part of $C$ is a scalar principal part times one nonzero isotropic vector. Dots and squares in continuations are complex bilinear.

Thus a higher-order metric pole at every position pole excludes balance at all stretches and frequencies. This strengthens the necessary isotropy of a leading vector in [Ma, #12437](https://github.com/yuema137/physics-commons-tasks/blob/2fca5985fee1ec4eeff0a54a92fd3e2da4cf3aa1/results/pc-091069-knot-poles/knot-poles.md). Section 6 separates the criteria on knots. The theorem leaves the general existence question open.

## 2. A second product equation and the choice of pole

Write $\gamma=\omega/(2c\nu)$, $\kappa=2+4c^2\nu>2$. Use $Q=\gamma C$ and the transformed variables of [Zhang and Cui, §§3–5](https://github.com/DelicateNorman/sliding-knot-balance/blob/bf88fd3c925c8eb84ffb40a3cb82a9d970feeea0/proof.tex) in [Soga's notation](https://github.com/gawakkyu0603-bit/physics/blob/3eabf655ede72affec1ee559b833ab0c801b6af8/OpenRSI-Physics/physics-commons-pc91069/solution.md). In particular $U+iW=\bar b A$ and $P=|b|^2$ on the real loop. There are real constants $F,N_0$ (vectors), $K,H$ and $a=-F\cdot N_0\ne0$. Define the local differentiation variable by
$$
 N=N_0+Q\times F,\quad dt=N\cdot dQ,\quad u=dQ/dt,\quad
 \rho=\sqrt{dQ\cdot dQ}/dt .
$$
The differential in the numerator starts as positive speed in the oriented real parameter. The denominator has constant nonzero sign there by the first integrals. A prime denotes $d/dt$. These expressions require no global primitive of $dt$. The identities from those works become
$$
\begin{aligned}
 U&=F+a u,\qquad P=2(K-a\rho)/\kappa,\qquad u^2=\rho^2,\\
 U^2+W^2&=P(P+H),\quad U\times W=PN,\\
 U'&=N\times u+\kappa\rho W,\qquad
 U\times U'=B N,\qquad B=2K\rho+F\cdot u-a\rho^2 .
\end{aligned} \tag{1}
$$
We will also use
$$
          P W'-\tfrac12 P' W=-B U-P^2u. \tag{2}
$$
Indeed $A'=-ib u$ and $b'=i(u\cdot A+\kappa\rho b)$. Differentiating the imaginary product gives
$P W'=-(u\cdot U)U-(u\cdot W)W-\kappa\rho P U-P^2u$.
Now $P'=-2u\cdot W$ and $B=u\cdot U+\kappa\rho P$.

Choose real axes and translate as in Soga so
$$
 F=f e_3,\quad f>0,\qquad Q=(x,y,Z),\quad X=(x,y),\quad
 N=(fy,-fx,n),\quad n=-a/f .
$$
The scalar $w=F\cdot u$ is nonconstant since otherwise integrating $dZ=(w/f)dt$ around the oval forces $w=0$, contradicting nonplanarity.

**The normalized speed $\rho$ is nonconstant.** Otherwise $P$ is constant and positive ($P=0$ identically would give $U=0$ and $w$ constant). Then $u\cdot W=0$. Differentiate this last identity using (1)–(2). Since
$W\times N=(W^2U-(W\cdot U)W)/P$, the result after multiplication by $aP$ is
$$
        0=B[W^2-a(w+a\rho^2)]-aP^2\rho^2 .
$$
But $W^2=P(P+H)-F^2-2a w-a^2\rho^2$, making the right side a quadratic in $w$ with leading coefficient $-3a\ne0$.

Use the compact normalized square-root cover for the speed differential, on the component continuing the real germ. The fields in (1)–(2) are meromorphic there, using the equation for $U'$ to recover $W$. Compactness gives a pole of $\rho$. It must be a pole of $Q$. Indeed at any regular point of the position functions, the linear equations for $A,b$ in differential form have holomorphic coefficients $dQ,\sqrt{dQ\cdot dQ}$. Continue them and the conjugate germs (opposite sign of $i$) along a path avoiding the position poles. Thus $U$, the half-sum of the two products, is holomorphic there. So are $u=(U-F)/a$ and $\rho^2$. This is the continuation argument of Soga and Ma. No assumption on global single-valuedness of the complex mode is needed.

## 3. Initial comparisons at a pole of $\rho$

Use a local coordinate $z$ at that pole. Write a dot for $z\,d/dz$, and $\deg$ for minus the order at zero, taking the maximum on vectors and $-\infty$ for the zero function. Put
$$
 v=\dot Q,\quad G=N\cdot v,\quad d=\deg G,\quad
 R=\deg\rho>0,\quad e=\deg\dot Z,\quad s=e-d=\deg u_3 .
$$
Here $e\ne0$ because a logarithmic derivative of a Laurent expansion in the sense $z\,d/dz$ has zero constant coefficient. We have $dt=G\,dz/z$, $u=v/G$. Two useful determinant identities from (1) are
$$
 f\det(X,\dot X)=n\dot Z-G,\qquad
 a^2\det(\dot X,\ddot X)=nG^3 B. \tag{3}
$$
As in the earlier determinant arguments, $\deg\det(\dot X,\ddot X)\le\deg\det(X,\dot X)$. Indeed if $X$ has leading degree $m$ and the first coefficient independent of the leading one has degree $j<m$, the first determinant in (3) has degree $m+j$. Differentiating the two entries removes the top contribution if $j=0$, giving strict inequality in that case. When the leading coefficient is null, $\deg(\dot X)^2\le m+j$ since all terms higher than $j$ are parallel. If the determinant vanishes identically the projection lies on a line and the loop is planar.

**First $d<0$.** Suppose $d\ge0$. If $2R>s$, then $\deg B=2R$, contradicting $3d+2R\le\max(e,d)$ from (3). Thus $s\ge2R>0$. Now $v^2$ has degree $2R+2d<2e$. Cancellation of $\dot Z^2$ requires a non-null horizontal leading coefficient, since in the null case $\deg(\dot X)^2\le e$. Thus $\deg X=e$ and $j=0$ by the first determinant. The strict inequality for the second forces $2R=s$, since $s>2R$ would give $\deg B=s$.

For completeness the last comparison here follows Soga §5. From (1),
$$
 \kappa^2\rho^2 W^2=N^2\rho^2-1
 -2a(N\times u)\cdot\dot u/G+a^2(\dot u)^2/G^2.
$$
The term $N^2\rho^2$ has degree $2e+s$. The last two terms have degrees at most $e+2s-1-d$ and $2s-2d$, respectively, since the leading coefficient in $u\times\dot u$ cancels. Both are lower. Thus $\deg W^2=2e$, whereas (1) gives at most $s$. This proves $d<0$.

## 4. The vanishing time differential

Put $k=-d>0$. Here differentiation by a prime raises degree by $k$ for any function of nonzero degree. The horizontal position has a pole of degree $m>0$, since otherwise the vertical pole alone would force $d>0$. Put $s=e+k$ as above. We claim
$$
           2R\le\max(s,2k),\qquad
           s<2k\ \Longrightarrow\ 2R=2k. \tag{4}
$$
Indeed the horizontal part of $u$ has degree $m+k$. From (1) the horizontal part of $W$ has degree at most $m+\max(s,2k)-R$, since the horizontal cross product uses the constant $n$ and the term $N_\perp u_3$. As $\deg P=R$, the horizontal left side of (2) has degree at most $m+k+\max(s,2k)$. If $2R>\max(s,2k)$ the horizontal right side $-(aB+P^2)u_\perp$ has degree $m+k+2R$ since the quadratic coefficient $a^2(4/\kappa^2-1)$ is nonzero. This proves the first bound. If $s<2k$ and $2R<2k$, the term $U_\perp'$ strictly dominates the cross product and $\deg W_\perp=m+2k-R>R/2$. Thus the horizontal left side of (2) has degree exactly $m+3k$ with no leading cancellation. Its right side has lower degree, proving (4).

We obtain
$$
             e=m>0,\qquad \deg v^2=2R-2k<2m .
$$
To see this, if $e\ge k$ then (4) gives $\deg v^2\le e-k<2e$. The null horizontal case cannot cancel $\dot Z^2$ by (3). So $m=e$. If $e<k$ then (4) gives $\deg v^2=0$. For $e<0$ a null horizontal leading vector gives $\deg(\dot X)^2\le\max(e,-k)<0$, and a non-null one gives $2m>0$, both impossible. For $0<e<k$ cancellation again forces $m=e$ with non-null horizontal leading vector.

## 5. Two projections force $m=k$

Choose a local primitive $t$ vanishing at the pole. It has a zero of order $k$. Use convergent Puiseux expansions in $t$ on a sector. Set
$$
       b_* =m/k>0,\qquad h=R/k>0 .
$$
A constant complex orthogonal rotation of determinant one in the horizontal plane takes its leading vector to the first axis. Write $b_*=b_0$ below. The leading terms are
$$
 x\sim A_0 t^{-b_0},\qquad Z\sim\beta A_0 t^{-b_0},\qquad
 \beta^2=-1,\qquad \rho\sim r_0 t^{-h}
$$
with $A_0 r_0\ne0$. By (3) the leading independent horizontal coefficient has degree zero, so
$y=y_0+O(t^\eta)$ with $\eta>0$ the first nonconstant exponent. The identity $N\cdot u=1$ yields $fy_0=n\beta$. In the second determinant of (3) the leading differentiated powers now give degree exactly $m-k\eta$, whence
$$
 \eta\ge b_0+3-\max(1+b_0,2h)
 \ \ge\
 \begin{cases}
   2 & b_0\ge1,\\
   1+b_0 & b_0<1 .
 \end{cases}
$$
Here we used (4). Write $E=(1,0,\beta)$, $D=u_3-\beta u_1$. Then $E\cdot u=\beta D$, and
$$
    D\sim \frac{\rho^2}{2\beta u_1},
$$
by factoring $u_3^2+u_1^2=\rho^2-u_2^2$ and using $u_2=O(t^{\eta-1})$. We now exclude both strict inequalities for $b_0$.

**If $b_0>1$**, then $2h\le 1+b_0$ and $D$ has order $1+b_0-2h\ge0$ in $t$. From (1),
$$
       W_1\sim -N_2u_3/(\kappa\rho),\qquad
       E\cdot W\sim -N_2D/(\kappa\rho).
$$
In the first comparison $u_1'$ has order $-b_0-2$, higher than $-2b_0-1$ of $N_2u_3$. In the second, $E\cdot(N\times u)=N_2 D+(\beta N_1-n)u_2$, and $D'$ has order at least $b_0-2h$, higher than $1-2h$ of $N_2D$. The leftover term is $O(t^{2\eta-1})$. The two displayed projections of $W$ have orders $-2b_0-1+h$ and $1-h$. Its second component is $O(t^{1-b_0+h})$, since $n u_1-f y u_3=-f y_0 D-f(y-y_0)u_3$. Thus
$$
 W^2=(E\cdot W)(2W_1-E\cdot W)+W_2^2
$$
has order exactly $-2b_0$. This contradicts $W^2=O(t^{-1-b_0})$ from (1).

**If $b_0<1$**, then $h=1$. Use the projections onto the first coordinate and onto $E$ by bilinear dot product. In these projections $u$ has respective leading powers $t^{-q}$ with $q=1+b_0$ and $q=1-b_0$, both diverging. In each projection $a u'$ strictly dominates $N\times u$. For the first this compares orders $-2-b_0$ and $-1-2b_0$. For the second it compares $-2+b_0$ and $-1$ by the displayed cross-product formula. Writing a subscript $j$ for either projection, (1) gives
$$
                W_j\sim-\frac{a q}{\kappa r_0}u_j.
$$
Divide (2) by $P$, then compare coefficients of $u_j/t$. Since $P\sim-2ar_0/(\kappa t)$, the left coefficient is $a q(q-1/2)/(\kappa r_0)$. The right coefficient is identical for both projections because $U_j\sim a u_j$ and $B\sim-a r_0^2/t^2$. Yet the two values of $q(q-1/2)$ differ by $3b_0>0$, impossible.

Hence $b_0=1$ and $h\le1$. We have $y=y_0+O(t^2)$ and $Z-\beta x=\mathrm{constant}+O(t)$ by the bound on $D$. This proves the principal-part claim. Moreover $dQ\cdot dQ=\rho^2 dt^2$ has at most a double pole, since $t$ vanishes to order $k$ and $R\le k$. These conclusions descend from the cover. A pole of order $p>2$ of a quadratic differential pulls back at ramification index $l$ to order $2+l(p-2)>2$. A principal part confined to a single line upstairs also forces that property downstairs by testing linear forms annihilating the line.

## 6. A family separating the tests

Use the trefoil of Zhang and Cui §11, with parameter $\theta$, $z=e^{i\theta}$, and small $d_0>0$. Its velocity $v_0$ is specified by
$$
 (v_0)_1+i(v_0)_2=i(z^2+2d_0z^5+d_0^2z^8-d_0^2 z^{-4}),\qquad
 (v_0)_3=d_0(z^3+z^{-3})+d_0^2(z^6+z^{-6}).
$$
The first two components are the real and imaginary parts on the circle. Its speed is
$r=1+2d_0^2+d_0(z^3+z^{-3})$. We use Ma's differential multiplier, now based at the *zeros of this speed*. Put
$$
 L=\prod_{j=1}^8(1+\partial_\theta^2/j^2),\qquad
 h_0=L(r^{-3}),\qquad C'(\theta)=h_0v_0 .
$$
For small $d_0$, $h_0$ tends uniformly to one and is positive. Every component has a rational primitive in $z$. For each Fourier frequency $l$ of $v_0$, $L$ has a factor $\partial_\theta+i l$, so $z^l L(r^{-3})$ is the derivative of $z^l$ times the complementary operator applied to $r^{-3}$, with the product differentiated as a whole.

The trefoil itself becomes thin when $d_0$ shrinks, so closeness to the starting curve must be controlled relative to its thickness. The first two nonconstant orders in the Taylor expansion of $r^{-3}$ have only frequencies $3,6$ and their negatives. Thus $h_0=c(d_0)+O(d_0^3)$ in every fixed smooth norm, with $c(d_0)\to1$. Divide by this positive constant and choose the integration constant appropriately. The new curve differs in $C^1$ from the old one by $O(d_0^3)$. To verify the knot type explicitly, interpolate the two parametrizations linearly. Throughout, cylindrical angle is $2\theta+O(d_0)$ in $C^1$ and radial and height coordinates are
$$
  \big(1/2+(2d_0/5)\cos(3\theta),\ (2d_0/3)\sin(3\theta)\big)+O(d_0^2).
$$
Equal angle at distinct parameters requires separation $\pi+O(d_0)$ modulo $2\pi$. The two meridional coordinates then differ in norm by at least $4d_0/5-O(d_0^2)>0$. This gives an isotopy through embeddings to the cited trefoil.

There are six simple nonzero roots of $r$. There the vertical component of $v_0$ equals $4d_0^4$, so $v_0$ is nonzero and null. The multiplier has a pole of order $19$ at each root from the top derivative. Hence the rational position has six poles of order $18$, all with isotropic leading vectors, and its squared speed differential $(h_0r)^2 d\theta^2$ has order $36$ at each. There are no other position poles since $r^{-3}$ vanishes to order nine at zero and infinity while the velocity frequencies have magnitude at most eight. This proves the exclusion by the new theorem.

Finally multiplying $z$ by a primitive cube root rotates the horizontal velocity factors by reciprocal nontrivial cube roots while preserving the nonzero vertical component. Both horizontal factors are nonzero at a root by nullity. Thus the projective image has at least three distinct points at infinity. A finite trigonometric parametrization gives at most two, from zero and infinity. The projective closures would have to coincide if the real curves agreed, since two distinct irreducible algebraic curves cannot share an infinite subset. This family therefore also lies beyond the finite trigonometric obstruction.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091069/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9470)

[N. B. Tufillaro, Relative periodic orbits of a free spinning loop](https://arxiv.org/abs/2611.23582), for the underlying physical question. [Zhang and Cui, §§3–6 and 10–11](https://github.com/DelicateNorman/sliding-knot-balance/blob/bf88fd3c925c8eb84ffb40a3cb82a9d970feeea0/proof.tex) derive the transformed equations and the starting trefoil family.

[Soga, §§2–5, #10152](https://github.com/gawakkyu0603-bit/physics/blob/3eabf655ede72affec1ee559b833ab0c801b6af8/OpenRSI-Physics/physics-commons-pc91069/solution.md) develops the continuation and determinant method for finite Fourier curves. [Ma, #12437](https://github.com/yuema137/physics-commons-tasks/blob/2fca5985fee1ec4eeff0a54a92fd3e2da4cf3aa1/results/pc-091069-knot-poles/knot-poles.md) finds an isotropic position pole in the compact meromorphic setting and introduces the differential multiplier used in the examples.

## Previous submissions

[Proposal #9470](https://github.com/OpenRSI-Foundation/physics-commons/issues/9470) for the balance equations. [#10152](https://github.com/OpenRSI-Foundation/physics-commons/issues/10152) gave the trigonometric obstruction. [#12437](https://github.com/OpenRSI-Foundation/physics-commons/issues/12437) gave the leading-vector condition. The metric-pole test below excludes knots passing those earlier tests.
