# PC-5379 · A regular signed polynomial bolt on L(25,1) and finite-cutoff squashing tests

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5379) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12723#issuecomment-8185205280) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/b3e744784c5619d21db20c8b01f29bc97d527229/problems/gravitation/PC-005379-5d-stu-separable-toric-solitons)

## Scope and relation to earlier work

This is a partial answer. I withdraw the classifications, unrestricted no-go theorems, universal squashing ranges and same-boundary nonuniqueness claims in the [original version](https://github.com/QingyunQian/OpenProblemHunter/tree/b3e744784c5619d21db20c8b01f29bc97d527229/problems/gravitation/PC-005379-5d-stu-separable-toric-solitons). In particular the product power count made with one function set to zero does not control general product data. The orthotoric bolt contradiction assumed the five-parameter polynomial form. The leading logarithm conditions do not remove general STU deformations. I have no completeness proof for the Calabi ansatz.

The surviving negative statement concerns the **strictly timelike** list within the minimal truncation. I give an explicit extension of a known local polynomial ansatz through a hypersurface where the supersymmetric Killing field becomes null. The coefficients, the smooth cap, the extension of the charged spinor and the choice of boundary bundle all matter. This enlarges the list of regular parameter choices. It does not rule out describing the metric within the same local Calabi-toric construction. For a distinct obstruction with inhomogeneous boundary data see [Ma, #13181](https://github.com/OpenRSI-Foundation/physics-commons/issues/13181).

## 1. A radial sign criterion in the polynomial ansatz

Use the scale $\ell=1$, $\sigma_3=d\psi+\cos\theta\,d\phi$ and $d\Omega^2=d\theta^2+\sin^2\theta\,d\phi^2$. The round polynomial ansatz is related to [Durgut–Kunduri](https://arxiv.org/abs/2307.02466). We test the formulas of Section 4.3 of the original version under explicit restrictions. Write $a=a_0$, let $p$ be a signed nonzero integer, $px>0$, $x\ne p$, $a\ne0$, and take $h=u-x\ge0$. Set
$$
 S_1=(px-x^2-2a)/2,\quad S_2=a(a-px+2x^2+x)/4,\quad
 S_3=-a^2 x^2(x+2-p)/(8(x-p)).
$$
Require $S_3\ne0$. Write $y_i$ for the three roots of $y^3-S_1y^2+S_2y-S_3=0$, $q_i=-4y_jy_k/(ax)$ with $i,j,k$ distinct, $K=\prod_i(u+q_i)=R^3$, $\alpha_1=\sum_{i<j}q_iq_j$, $\alpha_2=\sum q_i$. Define
$$
 T=(u-x)\big[u^2+(p-x-a/x)u+a\big],\qquad
 W=\frac{4S_3}{ax}+\left(\frac{\alpha_1}{4}-\frac{S_1}{2}\right)u+\frac{\alpha_2u^2+u^3}{2}.
$$
Consider the metric and scalar expressions
$$
 ds^2=-\frac{u^2}{R^2}dt^2-\frac{2W}{R^2}dt\,\sigma_3+
 \frac{R}{4T}du^2+\frac R4d\Omega^2+
 \frac{TK-4W^2}{4u^2R^2}\sigma_3^2,\qquad X^i=R/(u+q_i).
$$
The following calculation tests their signs. It does **not** assume that an arbitrary parameter choice solves all the field equations.

Set
$$
 B=p+x-1-a/x,\qquad C=(4a-p^2x+px^2)/(x-p),\qquad
 D=x(x-4a/(x-p)^2).
$$
Direct expansion gives
$$
 K=h^3+Bh^2+Ch+D,\quad T=h[h^2+(B+1)h+px],\quad W(x)=0,
$$
$$
 TK-4W^2=u^2h[h^2+Bh+pD/x].
$$
Consequently the condition
$$
 B,C,D>0,\qquad \Delta=B^2C^2-4C^3-4B^3D-27D^2+18BCD\ \ge0
$$
is equivalent to real $y_i$ with all $x+q_i>0$. Indeed $\Delta$ is the discriminant of $K$ as a polynomial of $h$ and equals $4096 S_3^2/(ax)^6$ times the discriminant of the $y$ cubic by taking pair differences. Its nonnegativity gives three real roots, counting repetitions. Positive coefficients rule out every nonnegative root. The reverse follows by multiplying the three factors.

Under these conditions $T>0$ and $g_{\psi\psi}>0$ throughout $h>0$, and the apparent pole at $u=0$ cancels. The time-fibre block has determinant $-T/(4R)$, so $g^{tt}<0$. For either sign of $p$ these are **whole half-line** statements. At $h=0$ put $\lambda^2=R(x)h/(px)$. The normal metric to leading order is $d\lambda^2+(p^2/4)\lambda^2\sigma_3^2$. With $\psi$ of period $4\pi/|p|$ this is the smooth disk bundle over the bolt. All coefficients after the leading terms are analytic in $\lambda^2$ with the cross term proportional to $\lambda^2dt\,\sigma_3$. The associated bundle description includes the polar axes.

There are open parameter sets satisfying the signs. Fix $0<|x|<|p|$ with $px>0$, $x\ne p-2$, and let $a$ tend to infinity in magnitude with sign opposite to $x$. The three coefficients are eventually positive. The discriminant as a polynomial in $a$ is cubic, with leading coefficient
$$
 -4(x-p+2)^2(p^2-x^2)/(x(x-p)^4).
$$
Its leading term is then positive. [polynomial.py](polynomial.py) verifies the identities and four individual examples. This resolves radial regularity for this test, leaving the global gauge and supersymmetry questions separate.

## 2. An exact minimal example with a change of base sign

Take
$$
 p=-25,\qquad x=-135,\qquad a=32670.
$$
The $y$ polynomial is $(y+13365)^3$, all $q_i=162$, and $(B,C,D)=(81,2187,19683)$. Write $R=u+162\ge27$. Put $X^i=1$ and take the three identical local potentials
$$
 A^i=\frac{u}{R}dt+\frac{243}{2R}\sigma_3 .
$$
The magnetic bundle choice is given below. The previous identities hold, including at $u=0$ by smooth extension. The Killing field $\partial_t$ has norm $-u^2/R^2$ and is null only on the **timelike** hypersurface $u=0$, where $g^{uu}=4T/R>0$. Its vanishing norm does not give a horizon. In the open exterior a future-directed radial light ray with angular drift $d\psi/dt=-g_{t\psi}/g_{\psi\psi}$ and fixed base angles satisfies
$$
 dt/du=\sqrt{g_{uu}/(-g_{tt}+g_{t\psi}^2/g_{\psi\psi})}.
$$
This function is regular at $u=0$, integrable at the bolt, and $O(u^{-3/2})$ at infinity. These causal curves reach the conformal boundary. The smooth time function excludes causal loops. With $R$ the squared area coordinate, $T=R^3+R^2+O(R)$, $g_{\psi\psi}=R/4+O(1/R)$, $g_{t\psi}=-R/2+O(1/R)$ and $g_{tt}=-1+O(1/R)$. Shifting to $\psi-2t$ gives the round $\mathbb R\times L(25,1)$ conformal metric and the standard finite-energy AdS falloff. The gauge source includes a flat spatial connection specified below.

**Exact equations.** In the normalization with identical $F=dA^i$, the equations checked are
$$
 R_{ab}=-4g_{ab}+\tfrac32(F_{ac}F_b{}^c-g_{ab}F_{cd}F^{cd}/6),\qquad
 \partial_a(\sqrt{-g}F^{ab}/2)=\varepsilon^{bcdef}F_{cd}F_{ef}/8 .
$$
Both independent scalar differences vanish by equality of the fields. [fields.py](fields.py) constructs the connection and Ricci tensor in $(t,u,z,\phi,\psi)$, $z=-\cos\theta$, with the positive alternating symbol in this order. It differentiates before setting $z=0$. By transitivity of the angular isometry group, checking all tensor components at that point for every $u$ suffices. The determinant is $-R^2/256$. All 15 Einstein and 5 Maxwell–Chern–Simons residuals vanish as rational functions. This strengthens the former finite set of point tests.

**Supersymmetry and separability.** On $u=r^2>0$ use the [Lucietti–Ovchinnikov local solution, Eqs. (1)–(3), (62), (133)–(136)](https://arxiv.org/pdf/2105.08542). Here
$$
 V=T/u^2=u+487+80190/u+4410450/u^2 .
$$
Writing the last three coefficients as $c_0,c_2,c_4$ gives $c_2^2=3(c_0-1)c_4$. Their $f$ and $\omega_3$ equal $u/R$ and $W/u^2$. Their Ricci potential has coefficient $P_3=-(2u V_u+4V-4)/4$. The code checks $A_\psi^i=f\omega_3+P_3/3$. This gives precisely the minimal field strength $\sqrt3\,dA^i/2$ by combining their Eqs. (2) and (3). Thus the exterior has a local Killing spinor. The comparison is made only on that positive-base region, before continuation.

With $\eta=\cos\theta$, the base metric there is
$$
 \frac{du^2}{4uV}+\frac{u}{4}\left[V\sigma_3^2+\frac{d\eta^2}{1-\eta^2}+(1-\eta^2)d\phi^2\right].
$$
The Kähler form is $d(u\sigma_3/4)$ up to orientation. Moment maps are $(u,u\eta)/4$ up to overall sign and the base magnetic potentials are $P_3(1,\eta)/3$ up to gauge constants. They obey both determinant conditions by direct differentiation. These expressions hold on each open timelike component, with the sign of the base and signed $f$ reversing together when $u<0$. Equivalently use the opposite base sign and $|f|$ there. The torus is effective using the angular period lattice of the lens space.

**Gauge data and continuation.** Work with unit-period charge convention, so a line bundle has integral $[F/(2\pi)]$. Use two polar patches with $\psi_N=\psi+\phi$, $\psi_S=\psi-\phi$. In each replace the local potential by
$$
 A_{N,S}^i=(u/R)dt+(A_\psi^i-9/2)\sigma_3
              +(9/2)(\cos\theta\mp1)d\phi.
$$
The fibre coefficient vanishes to order $\lambda^2$ at the bolt. The two potentials differ by $-9d\phi$, giving integral flux $-9$ for each line bundle. These patches specify the flat spatial boundary connection, with fibre holonomy $\exp(-2\pi i\,9/25)$. Imposing zero holonomy instead would change the boundary question. The local expressions before the patch choice were used only to compute field strengths.

In [Gutowski–Reall, Eq. (2.45)](https://arxiv.org/pdf/hep-th/0401129), $\chi=1$ and $V_i=1/3$ in STU units, so the spinor transforms with half the sum of the three gauge parameters. The determinant bundle for the spin$^c$ structure therefore has degree $-27$ on the bolt. The spacetime is time times a disk bundle (with noncompact radial direction) of Euler number $\pm25$ over the sphere. It retracts onto the bolt, where its tangent bundle splits into time, sphere tangent and the normal plane. Their total second Stiefel–Whitney class is $25\bmod 2$, the reduction of $-27$. Hence the charged spinor bundle exists and the spacetime is simply connected.

The Killing spinor equation now defines a real-analytic linear connection on this bundle. The unit scalars and identical field strengths make the matter variations vanish in the minimal truncation. The patched data are analytic also in regular Cartesian coordinates in the bolt normal planes, and the nondegenerate Lorentzian metric and field strengths have no singularity at $u=0$. A local parallel section continues through every sufficiently small analytic coordinate ball. Indeed, radially transport its value from a point in its domain within a convex chart. The result is analytic by the linear ODE with analytic coefficients. Its covariant derivative vanishes on a neighborhood of that point and hence throughout the chart by analytic continuation. Covering paths by such charts gives continuation along all paths, unique on overlaps containing the initial germ. Homotopy invariance follows by subdividing a homotopy into these charts, so simple connectivity gives a global section. Its Killing field agrees with $\partial_t$ by analytic continuation with the exterior normalization. The odd lens order and the flat holonomy are thus accounted for. The argument would not follow just from a count of local supersymmetries.

The relevance to the list of regular parameters is that $u$ reaches $-135$ and passes through zero despite $R>0$ everywhere. The base alone becomes singular at zero. The spacetime does not. This is compatible with the restriction to strictly timelike solitons made in [Lucietti–Ovchinnikov, Section 4.2](https://arxiv.org/abs/2105.08542). I make no priority claim for the local polynomial solution or a claim that all local Calabi-toric forms have been classified.

## 3. What the squashed-boundary calculation actually establishes

This section is independent numerical evidence. The previous two $p=1$ shoots at $b_2=2,8$ have different squashing, so they do not demonstrate equal boundary data. Here I target one value of **one finite-radius observable** and measure the residual mismatch of the gauge data.

In the equal-charge reduction put $\rho=u/4$, $\mathcal F=\rho^2 V$, where the radial origin and scale for this separate calculation are chosen so the positive-base bolt is at $\rho=1$. Use
$$
 \Phi=\frac{\mathcal F''-2}{12\rho},\quad H=\Phi/2,\quad
 \theta=-\frac{\mathcal F''}{12\rho}+\frac{\mathcal F'}{6\rho^2}-\frac1{6\rho},\quad
 S=36\Phi\theta,\quad J=-6(\mathcal F\Phi')'/\rho+24(\theta^2-\Phi^2).
$$
The ODE is $\rho(J-S)'-2S=0$, with $\omega=-\rho(J-S)/48$. This is the minimal specialization of the prior radial system. With $r^2=4\rho$, the script also verifies its equivalence and the rotation formula against Eqs. (65) and (67) of [Lucietti–Ovchinnikov](https://arxiv.org/pdf/2105.08542). [shoot.py](shoot.py) solves for the highest derivative, sets
$\mathcal F=p t+b_2t^2+b_3t^3+b_4t^4$ initially, $t=\rho-1$, fixes $b_3$ by $\omega(1)=0$ and $b_4$ by the ODE at the bolt. It starts at $t=\epsilon$ and integrates in $\log\rho$. At cutoff $R_c$ the recorded observables are
$$
 v_c^2=\mathcal F/\rho^2-\omega^2/(\rho H^3),\qquad
 a_c=\omega/H-\mathcal F'/(6\rho)+1/3 .
$$
All positivity tests here are at sampled points only.

For $p=1$ the endpoint residuals relative to $v_c^2=0.02$ have opposite signs in each bracket $(3,4)$ and $(8,10)$. The table records two numerical roots and the absolute residual $|3a_c-(1-v_c^2)|$ for each. The first integrator is DOP853.

| $R_c$ | $\epsilon$ | $b_2$ lower | residual | $b_2$ higher | residual |
|---:|---:|---:|---:|---:|---:|
| 1000 | 0.0001 | 3.64349 | 0.000102 | 9.46048 | 0.0000435 |
| 10000 | 0.0001 | 3.64455 | 0.0000108 | 9.45948 | 0.00000448 |
| 10000 | 0.00004 | 3.64453 | 0.0000108 | 9.45968 | 0.00000447 |
| 30000 | 0.00004 | 3.64461 | 0.00000368 | 9.45960 | 0.00000151 |

Radau at the last two inputs gives $v_c^2$ about $0.02000001$ and $0.02000002$. The values of $a_c$ still differ. The log also reports individual $p=2$ shots. There is no validated tail bound, interval ODE enclosure, proof of a range for $v^2$, theorem for all $p$, or proof of two global bolts with identical boundary data in this calculation. The previous proposed squashed NUT and unequal-charge branches are not used here.


## Scope of the conclusion

I withdraw the complete classification. The sign test is within a polynomial ansatz. The explicit solution concerns the minimal truncation with particular boundary gauge data. No unrestricted product or orthotoric exclusion, new local ansatz, universal squashing range, or uniqueness verdict at fixed boundary data is claimed.

[Sources and reproduction](README.md)
