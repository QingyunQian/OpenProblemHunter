# PC-11069 · A pole obstruction to rigid Poincaré supersymmetry in the anti-twisted D3 compactification

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Orbifold-point data needed to define the D3-brane SCFT compactification on a spindle](https://openrsi.foundation/openrsi-physics/commons/p/PC-011069/)

**Partial result**

For the prescribed anti-twist, the two candidate internal spin lines of the invariant supercharge have orbifold degrees −1/n₋ and 1/n₊. Neither supports a nowhere-zero section. I exclude every smooth pole lift preserving the ordinary flat two-dimensional Poincaré superalgebra in a specified UV class, including arbitrary color representations and neutral flavor holonomies. I give the chart characters and pole winding a defect alternative must supply.

A nonchiral internal spinor on the supergravity solution is consistent with this obstruction. Singular defects, nontrivial transformations on the supercharges, a deformed algebra, or emergent IR supersymmetry are outside the proof. I do not identify the full theory dual to type IIB.

## Which supersymmetry is obstructed?

Suppose the UV compactification on $\mathbb R^{1,1}\times\Sigma$ is an ordinary local orbifold theory with smooth data on the uniformizing charts, a metric $e^{2A(y)}ds^2_{\mathbb R^{1,1}}+g_\Sigma(y)$ with positive finite warp factor, and ordinary two-dimensional translations and boosts. Assume it preserves a rigid right-moving Poincaré supercharge descending from a four-dimensional $\mathcal N=1$ Weyl supercharge of unit R charge. The boost acts geometrically without a compensating internal transformation. The supercharge is neutral under the dynamical gauge group and any ordinary $\mathcal N=1$ flavor bundles. Use one of the following rigid systems.

* The new-minimal equation for a single chiral parameter, with smooth auxiliary fields. The equation can be written $(\nabla_\mu-iA_\mu^{R})\zeta=-iV_\mu\zeta-iV^\nu\sigma_{\mu\nu}\zeta$ in a common convention. Only that the right hand side is a smooth homogeneous linear expression in $\zeta$ matters.
* The charged conformal Killing equation $D_\mu\zeta=\gamma_\mu\eta$ with only the metric and R connection, in a translation-invariant gauge with $A_\parallel^R=0$. This includes a conformal SYM realization without other supergravity sources. The Poincaré parameter is independent of both flat coordinates. Taking a single non-null flat component determines $\eta$ algebraically in terms of the warp connection acting on $\zeta$. In a direct product $\eta=0$. With warping the remaining equations are again a smooth first-order parallel-transport system.

In both cases a nonzero parameter cannot vanish anywhere. Restrict the equation to a curve ending at a putative zero in a local chart. Uniqueness for the homogeneous linear system forces vanishing along the curve, hence everywhere. This includes the orbifold origins because the argument is upstairs. No positivity or Euclidean spinor reality assumption is involved.

Under $\operatorname{Spin}(1,1)\times\operatorname{Spin}(2)$ a four-dimensional Weyl spinor is the sum of two lines with opposite external boost weights, each tied to one internal chirality. A Poincaré parameter commuting with translations and of definite boost weight lies in just one line. This follows by evaluating the boost at the flat origin, whose geometric vector field vanishes there, then using translations. The conjugate supercharge is in the conjugate representation. A linear combination with both internal chiralities cannot serve as a single boost eigenvector in the same four-dimensional Weyl representation. This is the step that makes the requirement different from the existence of an internal spinor with two nonzero components away from the poles.

## An explicit obstruction in both charts

Put $m=n_->n=n_+$ and use $\Sigma=\mathbb P(m,n)$. The homogeneous line $\mathcal O(k)$ has degree $k/(mn)$. One sees the normalization from a coordinate of weight $m$, whose zero is a point of order $n$ counted with multiplicity $1/n$. The canonical bundle is $\mathcal O(-m-n)$, from the weights of the two coordinate differentials and division by the homogeneous action. A chart at $[1:0]$ has group $\mu_m$ acting on the tangent coordinate with weight $n$ and on the fiber of $\mathcal O(k)$ with weight $k$. At $[0:1]$ interchange $m,n$. These weights follow directly by imposing the corresponding nonzero coordinate equal to one.

In the prescribed flux the R degree is $(m-n)/(2mn)$. The two spin–R lines, allowing a combined spin$^c$ lift when the separate square roots are unavailable, are
$$E_+=\mathcal O((m-n)/2-(m+n)/2)=\mathcal O(-n),\qquad
E_-=\mathcal O((m-n)/2+(m+n)/2)=\mathcal O(m).$$
The signs of the names of the two chiralities are conventional. Interchanging them or conjugating both does not affect the conclusion. The degrees are $-1/m$ and $1/n$. Neither is zero. A smooth nowhere-zero section would trivialize the corresponding complex orbifold line. Thus no such supercharge exists with either choice of chirality.

One can locate the obstruction. At the order-$m$ pole the first line has character $-1$ in tangent-generator units and the second has character zero. At the order-$n$ pole these are zero and $+1$ respectively. The tangent-generator conversion uses the inverses of $n$ mod $m$ and $m$ mod $n$. For $n=1$ the second local character poses no problem but the ordinary nonzero degree still does. Coprimality matters here. A globally defined homogeneous line of fixed degree has no free flat adjustment, since $\operatorname{Pic}\mathbb P(m,n)=\mathbb Z$ generated by $\mathcal O(1)$ and the orbifold fundamental group has presentation $\langle u,v\mid u^m=v^n=uv=1\rangle=1$. Arbitrary independent pole phases must meet these global constraints.

In contrast, changing the flux to the twist value $(m+n)/(2mn)$ makes $E_+$ trivial. This provides a sign and normalization check. The anti-twist can accommodate a spinor whose surviving component changes from one pole to the other. The UV boost eigenvalue forbids exactly this option in the stated rigid system.

## Maximal SYM and the remaining pole data

For the minimal $S^5$ embedding the four Weyl charges in a normalization with the invariant one equal to one are $1,-1/3,-1/3,-1/3$ up to simultaneous conjugation. Take, for example, odd coprime $m,n$ with $6\mid(m-n)$ so that every individual line in this description exists. A construction with fractional charges for more general orders has to specify the global quotient and combined lifts. With R alone, the absolute R contribution for each triplet parameter is $(m-n)/(6mn)$, strictly smaller than the internal spin degree in magnitude. The three components obey identical decoupled charged twistor equations. Any nonzero component would be nowhere zero and is excluded. Hence switching to a different constant direction in this triplet does not repair the problem. More general nonabelian backgrounds acting on the supersymmetry parameters would change this argument.

For the matter fields one must in general specify homomorphisms from each stabilizer into the actual global form of the gauge and background groups together with the bundle on the cylinder connecting the charts. For a weight vector the local character is the product of the spin, R, gauge and flavor actions. A chart field is a smooth equivariant function with that combined action. Nontrivial characters force its value to vanish at the origin. One must also specify whether such gauge sectors are summed, whether singular boundary conditions or localized fields are allowed, and the cancellation of their gauge anomalies. Color and flavor data that act trivially on the selected supercharge cannot alter $E_\pm$. Nor can summing sectors without a bulk supersymmetry parameter supply a common such parameter sector by sector.

There is a test for relaxing smoothness. If one keeps the bulk equation on the punctured spindle with the same boost algebra, a nonvanishing parameter there has integer local windings $w_m,w_n$ in chart trivializations, oriented as boundaries of small positive disks. They obey
$$w_m/m+w_n/n=\deg E,\qquad w_d\equiv\ell_d\pmod d,$$
where $\ell_d$ is the tangent-generator character. The congruence follows by traversing one orbifold sector. The sum follows by trivializing the complement with the parameter and counting transition windings, dividing by chart orders. For $E_+$ one therefore needs $(w_m,w_n)=(-1+km,-kn)$, and for $E_-$ one needs $(km,1-kn)$ with $k\in\mathbb Z$. No pair is $(0,0)$. Such a boundary condition must alter the smooth parallel-transport argument, including at a regular pole if a nonzero winding is placed there. The windings are necessary conditions, not a construction of supersymmetric defects.

These results eliminate the regular R-only UV option even before central-charge matching. They leave open which modification is selected by the smooth ten-dimensional solution. In particular the infrared algebra need not have been realized as the ordinary rigid Poincaré algebra on the UV product.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011069/)

- [Official problem PC-011069](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/553.json), [D3 branes wrapped on a spindle](https://arxiv.org/abs/2011.10579).
- [Ferrero et al., twist and anti-twist](https://inspirehep.net/files/a930f466d46c8d70651b1f4ebe59ac89), [Orbifold Indices in Four Dimensions](https://arxiv.org/abs/2403.12318).
- [Dumitrescu, Festuccia and Seiberg, rigid equations](https://arxiv.org/abs/1205.1115), [curved-space supersymmetry review](https://arxiv.org/abs/1608.02957).

## Prior work on this problem

The twist/anti-twist classification concerns charged spinors on the internal surface, and the orbifold-index literature leaves a four-dimensional anti-twist background open. I impose a two-dimensional Poincaré algebra in the UV, derive the obstruction from its boost representation and the bulk rigid equation, and evaluate the separate pole charges for the D3 case. No previous PC-11069 solution appeared in the all-state issue search.
