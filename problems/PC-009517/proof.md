# Shape relaxation in faceted Tolman fits and a two-sided axial-mean test

The original exact matched model is retained. The extension derives the shape response and the signed coefficient, and completes both sides of the ten-percent test.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9619#issuecomment-8111128617) suggested the variance correction and both axial thresholds.

## An exactly minimized faceted family

Consider an orthorhombic box of lengths $l_i$ with planar tensions $\gamma_i>0$ on the opposite face pairs. Use the crystalline tension $\gamma(n)=\sum_i\gamma_i|n_i|$. The Wulff body is the box of half-lengths $\gamma_i$, so put $G=(6\gamma_1\gamma_2\gamma_3/\pi)^{1/3}$. Consider the capillarity model restricted to rectangular nuclei with these facets, positive or zero line tension $\lambda/\gamma_i$ on each edge parallel to $i$, and total corner excess $4\pi c\ge0$. The path holds the coefficients fixed and decreases the positive pressure drive $p$ to zero. This is a model benchmark, not an atomistic fit.

At fixed volume $l_1l_2l_3=4\pi r^3/3$, the surface term $2\sum_i\gamma_i l_j l_k$ and edge term $4\lambda\sum_i l_i/\gamma_i$ are simultaneously minimized at $l_i=2r\gamma_i/G$ by the arithmetic-geometric mean inequality. Writing $b=6\lambda/(\pi G)$ the work there is
$$
 W(r)=4\pi[-p r^3/3+G r^2+b r+c].
$$
A constant corner contribution is a term in the developed-facet regime, not the cost of a zero-size nucleus. One can turn it on increasingly below the smallest critical radius without changing the barriers considered. The critical maximum satisfies
$$
 p=2G/r+b/r^2,\qquad W_*=4\pi(G r^2/3+2br/3+c).
$$
In particular $r$ is a volume radius, not the radius plotted in a surface-of-tension fit.

## Converting the barrier and certifying a fit

At a spherical dividing radius $R$ the assigned tension is $W_* /(4\pi R^2)+pR/3$. Stationarity gives $R_s^3=3W_* /(2\pi p)$ and $G_s=pR_s/2$. Thus for $x=b/(Gr)$, $y=c/(Gr^2)$,
$$
 R_s/r=[(1+2x+3y)/(1+x/2)]^{1/3},\qquad
 G_s/G=[(1+x/2)^2(1+2x+3y)]^{1/3}.
$$
In terms of the measured variable this yields
$$
 G_s=G+b/R_s+(c+b^2/(4G))/R_s^2+O(R_s^{-3}).
$$
Indeed at fixed $r$ the relative expansion is $1+x+y-x^2/4$, but $R_s=r+b/(2G)+O(1/r)$ changes the sign of the quadratic edge contribution when inverting. A two-point linear fit has intercept
$$
 I={R_2G_{s,2}-R_1G_{s,1}\over R_2-R_1}.
$$
Use the exact expressions to test $|I/G-1|\le\epsilon$ at any chosen sizes. Its leading bias for fixed radius ratio above one is $-(c+b^2/(4G))/(R_1R_2)$. A linear extrapolation removes the first-order line term while retaining a line-induced bias.

For a rigorous many-point size rule more generally suppose
$|G_s-G-b/R_s|\le C/R_s^2$ on the fit range, with measurement bounds $\sigma_i$. For intercept weights $w_i$ obeying $\sum w_i=1,\sum w_i/R_i=0$, the absolute error is at most
$$
 C\sum_i |w_i|/R_i^2+\sum_i|w_i|\sigma_i .
$$
For $R_i=L r_i$ with fixed ratios use $L\ge\sqrt{C\sum|w_i|/r_i^2\,/\,(\epsilon G-\sum|w_i|\sigma_i)}$ when the denominator is positive. This also shows why a narrow radius range can be unreliable. It requires a remainder bound, not just a slope.

### Concrete size test

Use unit particle volume and tension units $G=1$. Choose planar ratios $1:2:8$ scaled to this $G$, $b=0$ and $c=4$. For volume radii $r,2r$ write $x_1=(1+12/r^2)^{1/3}$ and $x_2=(1+3/r^2)^{1/3}$. The intercept is exactly $(2x_2^2-x_1^2)/(2x_2-x_1)$. The table gives rounded values.

|small radius|particles in smaller nucleus|intercept|
|---:|---:|---:|
|4|268|0.86606|
|8|2145|0.96791|
|12|7238|0.98593|
|16|17157|0.99213|
|20|33510|0.99498|

In this sweep the 12–24 pair misses a one-percent target and 16–32 passes. Setting $c=0$ gives exact recovery at **every** size in this same model. Rescaling $c$ proportionally to the square of the fitted radii holds the relative error fixed for arbitrarily large prescribed fit windows without changing the planar tensions. This rules out any size guarantee uniform in the unspecified corner energy.

## General nonnegative edge tensions

Write $l_i=(2r\gamma_i/G)e^{u_i}$ with $\sum_i u_i=0$ and let $h_i=\lambda_i\gamma_i$, $\bar h=\sum_i h_i/3$. The surface and edge part divided by $4\pi$ is
$$
 \frac{Gr^2}{3}\sum_i e^{-u_i}+\frac{2r}{\pi G}\sum_i h_i e^{u_i}.
$$
This strictly convex coercive expression has one minimum. Divide by $r^2$ and apply the implicit function theorem on the zero-sum plane at $1/r=0$, where the Hessian is $G/3$ times the identity. Projecting the first derivative yields
$$
 u_i=-\frac{6(h_i-\bar h)}{\pi G^2 r}+O(r^{-2}).
$$
Substitution gives $Gr^2+br+c_{\rm relax}+O(r^{-1})$ with $b=6\bar h/(\pi G)$ and $c_{\rm relax}=-6\sum_i(h_i-\bar h)^2/(\pi^2 G^3)$. The expansion is analytic in inverse radius after scaling out $r^2$, so the derivative of the omitted work is $O(r^{-2})$. The same barrier conversion therefore gives second-order coefficient $c+c_{\rm relax}+b^2/(4G)$. For equal edge tensions 0.1, face ratios 1, 2, 8 scaled to G = 1 and c = 0, this is -0.00528676. The positive edge-only result requires the original matched choice or an explicit check of the variance.

## Growing facets and the low-index mean

A separate geometric test uses a diagonal pair of truncating planes at all eight corners, with signed normals $(\pm1,\pm1,\pm1)/\sqrt3$ carrying support $(\sum\gamma_i-d)/\sqrt3$. At $0<d<\min\gamma_i$ each removes an orthogonal tetrahedron of volume $d^3/6$ and creates a triangle of area $\sqrt3\,d^2/2$. Negative $d$ leaves the box unchanged. With the support function of this polytope as tension and only surface and volume work, the exact Wulff intercept at that path point is
$$
 G(d)=[G^3-d_+^3/\pi]^{1/3}.
$$
Indeed the surface work on the unit Wulff body is three times its volume by the divergence theorem, and scaling it gives the spherical barrier formula above. For $d(p)=a p^\nu$, $\nu>0$, the extra facet contribution is $-a^3p^{3\nu}/(3\pi G^2)+o(p^{3\nu})$ and $p\sim2G/R_s$. Its power need not be integral. The correction is specific to corner nucleation of facets; it does not follow merely by counting edge lengths.

For the axial tensions $g,g,ag$ with $a>0$ the mean-to-Wulff ratio is $M=(2+a)/(3(6a/\pi)^{1/3})$. Its logarithmic derivative is $2(a-1)/(3a(a+2))$. It decreases to $(\pi/6)^{1/3}$ at one and then increases. Overestimation by at least ten percent occurs when $\pi(2+a)^3\ge162(1.1)^3a$, i.e. below the smaller root 0.143490 or above the larger 5.002207, including equality. Underestimation by at least ten percent occurs when $\pi(2+a)^3\le162(0.9)^3a$, between 0.341499 and 2.615424 inclusive up to rounding. These tests apply only to the box. The diagonal planes vary the volume at fixed axial tensions.

No claim is made that a particular simulated material has these line or corner constants. A quantitative diagnosis for such a material would require its shape family, path, and finite-size data.
