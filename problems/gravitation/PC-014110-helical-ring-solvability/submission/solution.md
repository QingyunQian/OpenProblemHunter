# PC-14110 · A second-order obstruction to balancing a helical black string on several rotation planes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A regular higher-dimensional vacuum black hole with one axial symmetry](https://openrsi.foundation/openrsi-physics/commons/p/PC-014110/)

**Partial result**

In the specified local second-order theory for thin neutral strings with fixed windings in D ≥ 7, the leading free energy is flat in the distribution of radii at fixed length. The projected balance equation forces equal absolute windings on all occupied planes because bending strictly exceeds the magnitude of the small-spin Myers–Perry response. This leaves only planar circles in that regular thin limit.

This is an effective-theory obstruction, conditional on a local second-order stationary expansion and the specified spin prescription. It leaves D = 5,6, singular thin limits, other horizon topologies and the full exact existence question open.

## Scope of the obstruction

The leading blackfold construction suggests bending a neutral string along a closed orbit of one spatial rotation with different integer weights on mutually orthogonal planes. The leading balance fixes the tangential speed but leaves flat directions in the shape of the orbit. A correction to the common angular velocity cannot in general solve the equations along these directions.

I test the next local stationary equations in $D=n+4$ with $n\ge3$. The assumptions of the test are as follows.

* The seed is a neutral string in flat spacetime with fixed winding representation and a smooth thin limit. At fixed global temperature $T$ and common angular velocity $\Omega$, stationary shapes extremize the free energy. The elastic response on a flat world sheet with constant fluid velocity is the standard neutral second-order response at leading balance.
* I give the result both for the elastic truncation and for the local completion in which the projected rotation of the normal space acts as a slow transverse angular potential in the rest frame. Its susceptibility is that of a Myers–Perry hole times a line. The second-order functional in this completion consists of the elastic response and that susceptibility. This prescription specifies how the normal frame rotation is counted when there is just one ambient circle generator.
* For persistence under further corrections assume the remaining shape derivatives are little-oh of the second-order scale uniformly near the limiting orbit. Without that assumption this is a formal solvability test through second order. No convergence theorem for exact vacuum metrics is presumed.

Intrinsic world sheet curvature, world sheet gradients of the speed and ambient curvature vanish. The only component of the extrinsic curvature is the spatial-spatial one. All quadratic extrinsic contractions at given speed reduce to the squared curvature of the orbit. One normal curvature vector and one antisymmetric rotation matrix cannot make a rotation-invariant bilinear here. The normal space has dimension $n+2\ge5$. At quadratic order the invariant of the slow normal rotation is its sum of squared angular rates. These observations motivate the local data. The restriction to $n>2$ also keeps the ordinary far-zone scaling $(r_0/L)^n$ beyond second order for a well-separated orbit.

## Shape and leading degeneracy

Write $X(\sigma)=\exp(\sigma J)X_0$ for $0\le\sigma<2\pi$, with a real skew matrix $J$ rotating each plane by integer $m_i$ per unit parameter. Let $R_i$ be the norm of the projection of the seed point into plane $i$. Take nonzero weights in the varying planes. A zero-weight displacement is a translation. Put

$$L^2=\sum_i m_i^2R_i^2,\qquad w_i=\frac{m_i^2R_i^2}{L^2},\qquad B=\sum_i m_i^2w_i.$$

The length is $2\pi L$ and $\sum w_i=1$. The unit tangent is $t=JX/L$, so the squared curvature is

$$\mathcal K^2=\frac{|Jt|^2}{L^2}=\frac{\sum_i m_i^4R_i^2}{L^4}=\frac{B}{L^2}.$$

With $v=\Omega L$, $k=\sqrt{1-v^2}$, $r_0=n k/(4\pi T)$, the leading free energy is

$$F_0=2\pi L C r_0^n,\qquad C=\frac{\operatorname{Area}(S^{n+1})}{16\pi G}.$$

Variation of $L$ gives $1-nv^2/k^2=0$, so $v_*^2=1/(n+1)$. At every $v$, $F_0$ is independent of the $w_i$ at fixed $L$. For two occupied planes the variation $\delta w_i=-\delta w_j$ is admissible within the same circle action. Each perturbed orbit is again invariant under that symmetry, though generally off balance. The horizon generator must retain one common $\Omega$ for the fixed representation. Adjusting the angular potentials independently would introduce freedom absent from this construction.

## Bending and normal rotation

The absolute magnitude of the elastic free-energy correction at leading balance, divided by $F_0$, is $c_n r_0^2\mathcal K^2$ with

$$c_n=\frac{(n+1)(3n+4)}{2n^2(n+2)}\xi(n),\qquad \xi(n)=\frac{n\tan(\pi/n)}{\pi}\frac{\Gamma(1+1/n)^4}{\Gamma(1+2/n)^2}.\tag{1}$$

This is $|\widetilde\lambda_1/P|/r_0^2$ in the stationary neutral theory. In an orthonormal arclength coordinate $u^s u^s=v_*^2/k_*^2=1/n$ at balance. Thus the same combination $\lambda_1+\lambda_2+\lambda_3/n$ multiplies $\mathcal K^2$ on the helical orbit as on a planar string. Denote the signed coefficient by $b_n$ with $|b_n|=c_n$. The proof allows either sign.

The ambient Killing action rotates the normal bundle too. Set $P_\perp=1-tt^t$. Take the squared norm of a skew matrix to be minus half the trace of its square. Put $M_2=\sum_i m_i^2$, including any fixed transverse rotation planes. In an orthonormal basis beginning with $t$, the first column below the diagonal is $Jt$ and the bottom block is $P_\perp J P_\perp$ restricted to the normal space. Hence

$$|P_\perp J P_\perp|^2=M_2-B.$$

In a frame carried by the ambient circle the normal frame rotates relative to parallel transport in the normal connection at the projected rate. Equivalently the normal-normal block of the derivative of the horizon Killing field is $\Omega P_\perp J P_\perp$. Dividing by $k$ converts Killing time to fluid proper time. Thus the local prescription in the second hypothesis has

$$\sum_\alpha \omega_\alpha^2=\frac{\Omega^2}{k^2}(M_2-B).\tag{2}$$

This expression is frame invariant. Counting the rotation once as a frame connection and once as an independent chemical potential would count it twice.

The locally straight seed is a Myers–Perry hole in $n+3$ dimensions times a line. For small independent spins $a_\alpha$ its horizon parameter $r_+$, mass parameter $\mu$ and local temperature obey

$$\mu=r_+^n\prod_\alpha(1+a_\alpha^2/r_+^2),\qquad 4\pi T_{\rm loc}r_+=n-2\sum_\alpha\frac{a_\alpha^2}{r_+^2+a_\alpha^2},\qquad \omega_\alpha=\frac{a_\alpha}{r_+^2+a_\alpha^2}.$$

The equations apply for both parities of $n+3$. The Gibbs density is $C\mu$ by the vacuum Smarr relation in $n+3$ dimensions, since the mass density is $(n+1)C\mu$. At fixed $T_{\rm loc}=T/k$ put $z=r_0^2\sum\omega_\alpha^2$. The temperature equation gives $r_+/r_0=1-2z/n+O(z^2)$. The mass equation gives $\mu/r_0^n=1-z+O(z^2)$. In particular the spin coefficient is unity.

## Projected shape equation

Set $\epsilon=r_0/L$. At leading balance the relative correction in the local completion is

$$\frac{F_2}{F_0}=\epsilon^2\left[b_n B-\frac1n(M_2-B)\right].\tag{3}$$

For the pure elastic truncation omit the second term. Equation (3) only uses the correction restricted to the leading stationary set. It makes no extrapolation of the balanced elastic coefficient to arbitrary speed. A change of representative embedding at the correction order changes the leading energy by a multiple of its leading equations, zero identically along that set.

Take the difference of two weight derivatives at fixed $L,T,\Omega$. This kills $F_0$ identically, even if the corrected speed has yet to be found. Divide by $F_0\epsilon^2$ and take the thin limit. Smoothness of the coefficient as $v\to v_*$ gives the necessary equation

$$0=(b_n+1/n)(m_i^2-m_j^2)\tag{4}$$

for every pair of occupied planes, with $b_n$ alone in the elastic truncation. This also holds for an actual sequence of stationary points with the stated uniform derivative remainder. The variations in (4) are bounded in radius coordinates for weights bounded away from zero. An order-$\epsilon^2$ correction to the common speed cannot provide the missing term.

There is no cancellation. With $x=1/n<1/2$, the sine and cosine products give

$$\log\frac{\tan(\pi x)}{\pi x}=\sum_{j\ge1}\frac{(2^{2j}-2)\zeta(2j)}j x^{2j}.$$

In $4\log\Gamma(1+x)-2\log\Gamma(1+2x)$ the linear terms cancel and the even powers are precisely the negatives of this series. Thus

$$\log\xi(n)=\sum_{h\ge3,\ h\ {\rm odd}}\frac{(2^{h+1}-4)\zeta(h)}{h n^h}>0.$$

All series converge absolutely. In particular

$$c_n-1/n>\frac{n^2+3n+4}{2n^2(n+2)}>0.$$

This gives a positive lower bound on the magnitude of the projected residual per unit $|m_i^2-m_j^2|$, for either sign of $b_n$. Even a susceptibility of either sign with magnitude at most the Myers–Perry value would leave an obstruction.

If all occupied weights have the same absolute value $m$, then $J^2 X_0=-m^2 X_0$ after translation off any fixed axis. The whole curve lies in the plane spanned by $X_0$ and $JX_0$, since $X(\sigma)=X_0\cos(m\sigma)+(JX_0/m)\sin(m\sigma)$. Multiple traversal does not make this a helical embedding. Thus the genuinely nonplanar leading candidates with several distinct occupied windings cannot satisfy this second-order stationary test.

The conclusion is local to the proposed thin-string construction. It leaves open curves degenerating to overlapping strands on the thickness scale, increasing winding numbers, independent large transverse spins, nonlocal corrections at the same order and other black-hole families. In dimensions five and six the ordering behind the test is unavailable. An exact solution of the vacuum existence question would require further input.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014110/)

- [PC-14110](https://openrsi.foundation/openrsi-physics/commons/p/PC-014110/) and [Emparan et al., New Horizons for Black Holes and Branes](https://arxiv.org/abs/0912.2352), §3 for the leading orbit construction and minimal symmetry proposal.
- [Armas et al., The Young Modulus of Black Strings and the Fine Structure of Blackfolds](https://arxiv.org/abs/1110.4835) for elastic response. [Armas and Harmark](https://arxiv.org/abs/1406.7813v2), §§3, 4.1 and especially (4.4)–(4.6), for stationary rotation couplings and the magnitude of the balanced bending coefficient. Their black tori have different embedding data from a single multiply winding orbit.
- [Myers–Perry thermodynamic formulas](https://arxiv.org/abs/1206.2015), §3, for the local small-spin expansion.
