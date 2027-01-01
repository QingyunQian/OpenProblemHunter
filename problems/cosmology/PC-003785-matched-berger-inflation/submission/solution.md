# PC-3785 · Identical 60-fold thresholds from matched periodic and isolated anisotropic inflationary caps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do periodic boundaries bias simulations of inflation from strongly inhomogeneous data?](https://openrsi.foundation/openrsi-physics/commons/p/PC-003785/)

**Partial result**

For a specified smooth plateau with an exit, I construct a two-parameter family of exact Einstein–scalar data on a torus and on an asymptotically expanding homogeneous slice. The matched high-curvature cap is nonspherical and has nonzero shear. Its central volume reaches 60 accelerated e-folds across a local amplitude and curvature threshold. The two thresholds agree by finite propagation speed. The entire initial causal past of that inflating volume lies in the positive-curvature cap, while the homogeneous exterior by itself fails to inflate for even one e-fold.

The data coincide on an entire cell including the compensating region. The measured ball remains causally isolated even from this region. The result leaves open a size threshold at fixed curvature and the boundary bias once the exterior can influence inflation. It uses small nonzero anisotropy and a sufficiently narrow smooth end of the plateau.

## Observable and result

Take Einstein gravity with reduced Planck mass $M$ and one canonical scalar. Fix $H_0>0$. Write $F(y)=1$ for $y\le0$, $F(y)=0$ for $y\ge1$, and between them set

$$F(y)=\frac{\exp[-1/(1-y)]}{\exp[-1/y]+\exp[-1/(1-y)]}.$$

This is smooth and strictly decreasing in the transition. Use $V(\phi)=3M^2H_0^2 F(\phi/w)$ for any sufficiently small fixed $w>0$. On the initial slice let $\phi_0<0$ be the value in the central cap and $\phi_b=-M/100$ the value outside the fluctuation. Define amplitude $d=\phi_b-\phi_0$, positive because the core lies deeper on the plateau. Denote by $L$ the minimum initial proper distance from the centre to the edge of the prescribed homogeneous high-curvature cap. All matching radii can be taken proportional to its curvature radius $A$. This is the size of the core of the fluctuation in field, velocity and shear.

Follow a small central ball along unit-speed normal geodesics. Define $b$ as the cube root of the local volume expansion, $b(0)=1$, and count $N=\log b$ through the first loss of acceleration $\ddot b=0$ on the expanding branch. The volume of the ball obeys the same law in the protected region below. I prove that near a particular threshold the critical amplitude $d_*(k)$ is strictly increasing in the curvature parameter $k$ and identical for both outer conditions. Success means $d\ge d_*(k)$, equivalently $k\le k_*(d)$ locally. There are successes and failures on the two sides of the curve. This is a threshold for the stated region. The construction does not define success by the existence of an unrelated inflating point elsewhere.

## Constrained data with a nonround positive-curvature core

Use the expanding convention $B^i{}_j=\tfrac12\gamma^{ik}\partial_t\gamma_{kj}$ in normal time. Write $B=H I+\sigma$ with trace-free $\sigma$, and $\Pi=\partial_t\phi$. The constraints are

$$R+6H^2-\operatorname{tr}\sigma^2=M^{-2}(\Pi^2+|D\phi|^2+2V),\qquad D_j B^j{}_i-D_i\operatorname{tr}B=M^{-2}\Pi D_i\phi.$$

Fix $u=3/8$, $0.24<k<0.26$, $A=1/(H_0\sqrt k)$ and $H_i=H_0\sqrt{1+u-k}$. Start with a round three-sphere cap of radius $A$ to round angle $\chi_0=\pi/4$. In the cap replace its metric by

$$A^2[e^{-2s}(\omega_1^2+\omega_2^2)+e^{4s}\omega_3^2],\tag{1}$$

with $\omega_i$ the left-invariant orthonormal coframe of the unit round $SU(2)$ sphere. Here $s>0$ is sufficiently small and fixed. Return smoothly to the round metric outside the cap by cutting $s$ off in round polar distance before $\sin\chi=3/4$. Here and below the cap radius refers to the first exit defined using the initial intrinsic metric. The cap radius is exactly $L=e^{-s}A\chi_0$. The metric is bounded below by $e^{-2s}$ times the round metric until first exit, and an initially horizontal one-parameter subgroup attains the bound. For fixed cap angle this geometric length varies with curvature. At fixed curvature, varying the angle within the causal margin changes the length but leaves the local expansion history unchanged. No independent size threshold follows.

Extend the round collar radially using areal coordinate $r=A\sin\chi$ and

$$\gamma=\frac{dr^2}{1-2m(r)/r}+r^2d\Omega^2,\qquad R=4m'(r)/r^2.$$

Initially $m=r^3/(2A^2)$. Between $3A/4$ and $4A/5$ taper its derivative smoothly to zero with a cutoff between zero and one. There $2m/r\le(r/A)^2$. Farther out decrease the constant mass smoothly to zero with $|4m'/r^2|<3(u-k)H_0^2$ on the decreasing part. A sufficiently broad scaled bump in $-m'$ with total integral equal to that mass does this. Throughout the decreasing part $2m/r<1$. This gives an exactly flat annulus and a negative-curvature region compensating the positive cap.

On this part take $H=H_i$ and $\phi=\phi_0$. Use the shear

$$\sigma_{ij}=A^2 C_{ij},\qquad C_{ij}=\epsilon_i{}^{kl}D_k(R_{lj}-R\gamma_{lj}/4).$$

The three-dimensional Cotton–York tensor is symmetric, trace-free and divergence-free. These identities follow from the contracted Bianchi identity and the three-dimensional expression of Riemann in terms of the Schouten tensor. It vanishes on the conformally flat radial metric. Hence the momentum constraint is exact. Set

$$\Pi= M\sqrt{R+6H_i^2-6H_0^2-\operatorname{tr}\sigma^2}.$$

At $s=0$ the radicand is uniformly positive by the curvature bound. It stays positive under the smooth compact perturbation for sufficiently small $s$. In the cap all data are homogeneous in the left-invariant frame and $R$ is close to $6kH_0^2$, of order the inflationary curvature. The shear is genuinely nonzero. In an orthonormal frame the cyclic bracket constants of (1) are $v,v,z$ with $v=2e^{-2s}/A$, $z=2e^{4s}/A$ and $[e_1,e_2]=z e_3$. The Ricci eigenvalues are $vz-z^2/2,vz-z^2/2,z^2/2$, by the Koszul formula. Up to orientation $C_{33}=z(vz-z^2)$, which is nonzero. The central experiment is therefore nonspherical even before any signal from the transition could arrive.

## Matching a physical field fluctuation to an expanding exterior

In the flat annulus start with $m=0$, $\Pi=M H_0\sqrt{6(u-k)}$ and zero shear. Construct a second radial collar. Take $0<d<0.7M$ near the threshold identified below. With $\phi$ fixed first taper $\Pi$ down smoothly to $p=M H_0/20$. Then hold $\Pi=p$ and raise $\phi$ smoothly from $\phi_0$ to $\phi_b$ with $|\phi_r|\le0.7 M/A$. Put

$$H=H_i-\frac{p}{2M^2}(\phi-\phi_0)$$

on the ramp and keep $H$ constant on either side. This gives exactly $-2H_r=\Pi\phi_r/M^2$. The value $H_b$ at the far edge exceeds $1.03H_0$. With $\phi$ now fixed at $\phi_b$, increase $\Pi$ smoothly to $p_b=M\sqrt{6(H_b^2-H_0^2)}$. During the three operations solve the linear equation

$$4m'/r^2=\Pi^2/M^2+6H_0^2-6H^2+(1-2m/r)\phi_r^2/M^2.\tag{2}$$

At $m=0$ the right side is nonpositive. During the ramp this follows from $1/400+0.49k<6(1.03^2-1)$. Therefore $m\le0$ throughout by the integrating factor formula. All switches can be smooth with flat ends. Finally return the resulting constant negative $m$ to zero with a smooth nonnegative derivative compactly supported farther out. There keep $H_b,\phi_b$ fixed and use $\Pi^2=p_b^2+4M^2m'/r^2$ with positive root. This completes both constraints with $1-2m/r>0$. The radial lengths of the collars may all be prescribed in units of $A$, with the final bump normalized to the required mass difference.

One may also measure the proper radius to the start of the field ramp itself. Fix the round collar and compensation profiles in units of $A$, using the uniform curvature margin for the indicated interval of $k$. Before the velocity taper all distances then scale exactly with $A$. Use a fixed smooth taper shape over length $\delta A$ in areal radius. In units of $A$, equation (2) on this part starts at zero mass, with both its right side and its $k$ derivative bounded uniformly as $\delta$ decreases because the equation contains no velocity derivatives. The dimensionless mass and its $k$ derivative are $O(\delta)$ there. Thus the minimum proper radius to the field ramp is $A$ times a positive constant plus a correction inside the same factor of order $O(\delta)$ in $C^1$ with respect to $k$. It too decreases strictly with $k$ for a sufficiently short fixed taper. The proper distance adds across the successive round collars because the shortest exit from the inner part can be continued radially.

The result on $\mathbb R^3$ is exactly spatially flat expanding homogeneous data outside a finite radius. Put the whole compact disturbance inside a larger flat cubic cell and identify opposite faces. This gives smooth data on $T^3$. There is no elliptic rematching error. The field, velocity, shear, expansion and intrinsic metric on the entire cell agree pointwise in the two constructions. The torus repeats the disturbance and the noncompact slice has a single copy. The homogeneous exterior has a legitimate expanding scalar velocity. It supplies no automatic 60-fold success as shown below.

## Exact threshold and continuation to a smooth exit

First take the round cap $s=0$ in the auxiliary closed homogeneous development. Until the end of the plateau $\Pi=M H_0\sqrt{6u}\,b^{-3}$, and

$$H^2/H_0^2=1+u b^{-6}-k b^{-2},\qquad \ddot b/(b H_0^2)=1-2u b^{-6}>0.$$

The field excursion to $N$ e-folds is

$$D_N(k)= M\sqrt{6u}\int_1^{e^N}\frac{db}{b^4\sqrt{1+u b^{-6}-k b^{-2}}}.\tag{3}$$

In the instantaneous-end limit the threshold is $d_0(k)=D_{60}(k)+\phi_b$. The integrand is strictly increasing in $k$. Also $\partial_N D_N>0$ at the finite value 60, however small this derivative is. The bounds $1-k\le1+u b^{-6}-k b^{-2}\le1+u$ give $0.4M<d_0(k)<0.6M$. Hence the physical field ramp used above lies in the stated range. A larger $d$ keeps the core accelerating longer, whereas increasing $k$ at fixed $d$ decreases the number of e-folds. This is the origin of both thresholds.

Here is an exact specification for the positive-width potential and nonzero shear. Use the homogeneous closed development of (1) with the cap data above. In the invariant coframe evolve the spatial metric $G$, mixed expansion $B$, scalar and scalar energy $E=\Pi^2/2+V$ by

$$\dot G=2GB,\quad \dot B=(V/M^2)I-3H B-\operatorname{Ric}(G)^i{}_j,\quad H=\operatorname{tr}B/3,\quad \dot E=-3H\Pi^2,\quad \dot\phi=\Pi=\sqrt{2(E-V)}.$$

Here $\operatorname{Ric}(G)^i{}_j$ denotes the mixed Ricci matrix of the left-invariant metric. More explicitly, for diagonal lengths $a_i=\sqrt{G_{ii}}$ put $c_i=2a_i/(a_j a_k)$ in cyclic order. Then $\operatorname{Ric}^i{}_i=[c_i^2-(c_j-c_k)^2]/2$ without summation. The diagonal equations close by the initial symmetry. Use $N=\log(\det G/\det G(0))/6$ and $\sigma=B-HI$. The event ending acceleration is

$$V-\Pi^2-M^2\operatorname{tr}\sigma^2=0.\tag{4}$$

Indeed the normal Raychaudhuri equation gives $3\ddot b/b=(V-\Pi^2)/M^2-\operatorname{tr}\sigma^2$. These equations fix the threshold without an instantaneous-end prescription. On the plateau continue to $\phi=0$. In the transition use $y=\phi/w$ as time, multiplying the right sides of the $G,B,E,N$ equations by $w/\Pi$ and using $V=3M^2H_0^2 F(y)$. Let $\mathcal N(k,d,s,w)$ be $N$ at the first root of (4). Then the local threshold is specified by

$$\mathcal N(k,d_*,s,w)=60,\qquad \mathcal N(k_*,d,s,w)=60.\tag{5}$$

The scalar equation in (5) has a unique local solution with $\partial_k d_*>0$. To prove this, work near $k=1/4$, $d=d_0(1/4)$, $s=w=0$. Reaching the end of the plateau is a transverse event since $\Pi$ there is strictly positive. At $w=0$ the reparameterized transition equations keep $G,B,E,N$ fixed. The radicand $2(E-V)$ stays strictly positive from $y=0$ onward. The left side of (4) is $3V-2E-M^2\operatorname{tr}\sigma^2$, positive at the start, negative at the end and strictly decreasing with nonzero derivative at its interior zero. Thus the event is transverse in $y$ too. Smooth dependence on parameters on these finite intervals gives a smooth continuation of $\mathcal N$ to small $s,w$. At zero parameters it is the local inverse of $D_N(k)=d-\phi_b$. Consequently $\partial_d\mathcal N>0$ and $\partial_k\mathcal N<0$ there, and both signs persist for sufficiently small fixed positive $s,w$. The implicit function theorem proves (5), the stated orientation of the success inequality and the inverse curvature threshold. The limit $w\to0$ is used only to prove existence and transversality. The smallness needed can be severe because the plateau velocity after 60 e-folds is exponentially small.

The exactly homogeneous flat exterior on its own rolls to $\phi=0$ in less than one e-fold. Its initial $p_b/(M H_0)>\sqrt{6(1.03^2-1)}$ and $H_b/H_0<1.07$. While on the plateau the displacement by one e-fold if continued would be at least $p_b(1-e^{-3})/(3H_b)>M/100$. The strict inequality and the regular exit argument give an end of acceleration before one e-fold also for sufficiently small positive $w$.

## Causal proof of the boundary comparison

It remains to check whether (5) actually measures the evolution in both inhomogeneous problems. For the round homogeneous plateau, the largest distance traveled in the unit round reference metric by a causal curve from the initial slice up to any plateau time is bounded by

$$\int\frac{dt}{A b}\le\sqrt k\int_1^\infty\frac{db}{b^2\sqrt{1-k/b^2}}=\arcsin\sqrt k<\chi_0.$$

The bound uses only $u\ge0$ and holds independently of the number of e-folds. At the limiting threshold the margin to $\chi_0$ is strictly positive. In the anisotropic auxiliary development an upper bound on reference speed is $1/\min_i a_i(t)$ by the spatial metric. The integral of this speed up to the end of acceleration is continuous in the same parameter neighborhood. For the transition this follows by integrating $w/(\Pi\min_i a_i)$ over $y$. Hence a fixed small central ball has its entire past down to the initial slice strictly inside the cap through the event, on both sides of the threshold. This controls all directions rather than a radial null ray alone.

Local geometric uniqueness and finite propagation for the Einstein–scalar Cauchy problem now identify the development of this ball in each data set with the auxiliary homogeneous one through the event. The matching uses a domain of dependence and does not assume regularity of the distant future of the collars. The normal volume law, including (5) and the existence of both success and failure, is identical in both evolutions. Therefore

$$d_*^{T^3}(k)-d_*^{\mathbb R^3}(k)=0,\qquad k_*^{T^3}(d)-k_*^{\mathbb R^3}(d)=0.$$

In the successful examples the inflating volume has a whole causal past on the initial slice in the high positive-curvature region with nonzero shear. The low-curvature compensating region lies outside that past. Thus there is no general requirement that such volume descend from the low-curvature region of a torus. The zero shifts are a result for this specified family and observable. They do not control other profiles, regions reached by images before the end of acceleration or the volume fraction of an entire periodic slice.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003785/)

- [PC-3785](https://openrsi.foundation/openrsi-physics/commons/p/PC-003785/) and the finite-resolution matched-profile comparisons in [#8440](https://github.com/OpenRSI-Foundation/physics-commons/issues/8440). The result here gives exact threshold equality in a different family with a high-curvature domain of dependence.
- [Brady, Baumgarte and Clough](https://arxiv.org/abs/2607.06441v1) for the spherical asymptotically flat setting and the possible periodic bias. [Restrictions on Initial Conditions in Cosmological Scenarios](https://arxiv.org/abs/2509.26470) for the constraint issue.
- [Gourgoulhon, 3+1 Formalism and Bases of Numerical Relativity](https://people-lux.obspm.fr/gourgoulhon/pdf/form3p1.pdf), chapter 6, for the local transverse traceless Cotton–York construction.

## Prior work on this problem

[Earlier numerical comparison #8440](https://github.com/OpenRSI-Foundation/physics-commons/issues/8440) has an accepted zero-momentum flat-versus-expanding result. Here the comparison is directly between periodic and nonperiodic expanding data, with nonzero momentum and shear. For a different explicit matched family the agreement of the local amplitude and curvature thresholds and the causal past of the successful region follow analytically. The proposed broader numerical comparisons in that issue are not assumed.
