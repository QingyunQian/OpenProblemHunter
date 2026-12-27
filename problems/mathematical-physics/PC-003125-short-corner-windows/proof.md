# PC-3125 · Exact corner centering for every sufficiently short window

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem.** There exists $L_0>0$ such that for $0<L<L_0$ all minimizers on the unit square, modulo arclength-null sets, are the four corner windows with arms of length $L/2$. The comparison is against **all measurable** windows of length $L$.

Two points require uniform estimates. A competitor may put a vanishingly small fraction of its length on distant sides, and the two arms of a competing corner segment can be arbitrarily close to equal. In the proof we use the flux of the exact centered eigenfunction to retain strict inequalities at both scales.

## 1. A dual test and the centered flux

Let $C_L$ be the centered window at the origin and $\lambda=\lambda_1(C_L)$. We have $\lambda\to0$ by testing with a radial cutoff zero up to radius $L$, one beyond a small fixed radius and linear in log radius in between. Use $L$ small enough that $\lambda<1$. Let $H_\lambda$ be the mean-zero Neumann resolvent kernel, with eigenfunction denominators $\lambda_j^N-\lambda$ and the constant term omitted. Write $I(\mu,\nu)=\iint H_\lambda\,d\mu\,d\nu$ and $I(\mu)=I(\mu,\mu)$.

If a probability measure $\mu$ has an arclength density in some $L^p$, $p>1$, supported almost everywhere on $D$, then
$$
I(\mu)<1/\lambda\quad\Longrightarrow\quad\lambda_1(D)>\lambda. \tag{1}
$$
Indeed for $u$ with zero trace there, write $u=\bar u+v$ with $v$ mean zero. Since the square has area one, $\bar u=-\int v\,d\mu$ and Cauchy–Schwarz for the positive mean-zero form gives
$$
|\bar u|^2\le I(\mu)\left(\int|\nabla v|^2-\lambda\int v^2\right).
$$
The form is positive since the first nonzero Neumann eigenvalue is $\pi^2$. The trace embedding into every finite $L^q$ makes the dual pairing legitimate. Apply the strict test to the first eigenfunction, whose existence follows by compactness. No boundary regularity of $D$ is used.

Normalize the centered positive eigenfunction $u_0$ to have mean one. Its flux $d\mu_0=-\partial_\nu u_0\,ds/\lambda$ on $C_L$ is positive on the open arms by Hopf's lemma and has total mass one by integration. At the mixed endpoints its density is $O(\operatorname{dist}^{-1/2})$ for each fixed $L$. Indeed, in a half-disk about the junction the map $z=w^2$ gives a quadrant with one Dirichlet and one Neumann edge. Odd and even reflection give a regular solution of $-\Delta U=4\lambda|w|^2U$ in the disk. The isolated center is removable in the weak equation by finite Dirichlet energy and zero point capacity. At the square vertices the same regularity follows by direct reflection. These facts also justify integration by parts. On mean-zero tests the weak equation gives
$$
\int H_\lambda(x,y)\,d\mu_0(y)=(1-u_0(x))/\lambda.
$$
In particular the potential equals $1/\lambda$ on the whole centered window, endpoints included by continuity, and $I(\mu_0)=1/\lambda$.

## 2. The kernel near a corner

Write $t=r^2$ on the bottom arm and $t=-r^2$ on the left, where $r$ is distance to the corner. For $|t|,|s|$ small the kernel is
$$
H_\lambda(t,s)=-\pi^{-1}\log|t-s|+R_\lambda(t,s),\qquad
R_\lambda(-t,-s)=R_\lambda(t,s). \tag{2}
$$
Here and below all kernel constants are uniform for $0<\lambda<1$.

We record details of the remainder estimates. By even reflection the square kernel is the sum of four translates of the mean-zero resolvent on the side-two torus, with source $(\pm y_1,\pm y_2)$. This follows either by the cosine basis or by reflection of the equation and normalization. The torus kernel at displacement $z$ near zero has the form
$$
-\frac1{2\pi}\log|z|+F_\lambda(|z|^2)+S_\lambda(z),
\quad F_\lambda(v)=v\log v\,B_\lambda(v),
$$
where $B_\lambda$ is analytic with uniformly bounded derivatives on a small fixed interval and $S_\lambda$ is smooth and even in each coordinate, invariant under exchanging axes, with uniform local derivative bounds. To see this, multiply $-(2\pi)^{-1}\log|z|$ by the radial solution $\sum_{j\ge0}(-\lambda |z|^2/4)^j/(j!)^2$ and cut off radially. Applying $-\Delta-\lambda$ leaves a point source plus a uniformly smooth function, since the radial solution has derivative vanishing at zero. The remaining mean-zero coefficients are uniformly smooth by Fourier inversion on the torus, and the constant coefficient is fixed by normalization.

For points on the same arm, the image lengths are $|r-r'|$ and $r+r'$, each twice. On opposite arms all four lengths are $\sqrt{r^2+r'^2}$. This gives (2). In particular the remainder is bounded. Put $A=L^2/4$. In the coordinate $x=t/A\in[-1,1]$, write $\rho$ for the pushforward of $\mu_0$. It is an even probability measure. The constant potential identity and (2) give
$$
\lambda^{-1}=\frac{2}{\pi}\log(1/L)+O(1),\qquad
\int-\log(1\mp x)\,d\rho(x)=O(1). \tag{3}
$$
For the first estimate average the potential uniformly in the evaluation coordinate on $[-1,1]$, using the uniform integrability of $\log|x-y|$ there. For the second evaluate at the endpoints.

Also $\rho$ has density bounded by $C/\lambda$ on $|x|\le1/4$. The kernel is uniformly bounded below on the square by the image formula, whence $u_0\le 1+C\lambda$. In the disk of radius $L/2$ use odd reflection on both Dirichlet rays. Interior derivative estimates after scaling by $L$ give $|\partial_\nu u_0|\le Cr/L^2$ up to radius $L/4$, since the gradient vanishes at the corner. This gives the density assertion.

## 3. Comparing even an arbitrarily small imbalance

Consider a segment with arms $a,b\ge0$, $\ell=a+b\in[L/8,L]$, and write
$$
h=(a-b)/\ell,\quad d=(\ell/L)^2,\qquad
T(x)=Ad((1+h^2)x+2h).
$$
This maps $[-1,1]$ to $[-b^2,a^2]$. Transport $\rho$ by $T$ onto those arms and call the resulting measure $\mu_{a,b}$. Its arclength density belongs to some $L^p$, $p>1$, by the endpoint estimate above and the regularity at the origin. The log part of its energy changes exactly by $-\pi^{-1}\log(d(1+h^2))$.

We claim uniformly
$$
\left|\iint [R_\lambda(T(x),T(y))-R_\lambda(Ax,Ay)]\,d\rho(x)d\rho(y)\right|
\le o(1)\,[1-d+h^2]. \tag{4}
$$
Here are details controlling the cusp at the vertex. For $|u|,|v|\le5$ put $R^*(u,v)=R_\lambda(Au,Av)$ and $r=|u|+|v|$. The following bounds hold away from the coordinate axes, with $D=\partial_u+\partial_v$:
$$
|\nabla R^*|\le CA(1+|\log(Ar)|),\qquad
|D^2R^*|\le CA(1+|\log(Ar)|+1/r).
$$
At an axis crossing the one-sided first derivatives have jumps of size at most $CA(1+|\log(Ar)|)$, and the function is continuous. The smooth image sum is smooth in the two squared distances within each quadrant, by evenness of the summed images in each unsquared distance. For opposite signs the nonsmooth terms are $4F_\lambda(Ar)$. For equal signs they are twice the sum at arguments $Ar(1\pm\sqrt{1-w^2})$, $w=(u-v)/r$. For clarity, on $|w|\le1/2$ the smaller factor equals $w^2$ times a smooth positive function. Its $w$-derivative in the logarithmic expression is bounded after factoring out $Ar(1+|\log(Ar)|)$, and its second derivative adds at most a multiple of $|\log |w||$. Along $D$, $u-v$ is fixed, so second differentiation in $w$ carries $w^2/r^2$, absorbing that log. On $1/2\le|w|\le1$ both factors stay away from zero and the sum is smooth in $1-w^2$ by cancellation of odd powers of the square root. The estimates follow by differentiation, with diagonal values interpreted by continuity along $D$.

Under common scaling from 1 to $d(1+h^2)$ the gradient estimate gives an energy change bounded by $CA(1+|\log A|)(1-d+h^2)$, using boundedness of $r|\log r|$. It remains to shift both scaled coordinates by $2dh$. For $|h|\ge1/32$ the uniform oscillation $O(A(1+|\log A|))$ suffices. Otherwise average the two opposite shifts by evenness. For any intermediate shift the preimage of zero has absolute value at most $1/16$. In a fixed small neighborhood of zero both shifted marginal densities are bounded by $C/\lambda$ since the scaling is at least $1/64$. Consequently the integral of $1/r+|\log r|$ is bounded by $C(1+\lambda^{-2})$, by elementary integration in two dimensions near zero and boundedness outside. For the second difference, integrate the directional second derivative against the triangular kernel $(|2dh|-|z|)_+$ in the shift $z$. Include the point masses for first derivative jumps at crossings. For example a crossing in the first coordinate occurs at $z=-d(1+h^2)x$. Integration over $x$ gives a shift density bounded there by $C/\lambda$, and integration of the log in the second coordinate costs at most $C(1+|\log A|+\lambda^{-1})$. The simultaneous crossing has product measure zero. Together these estimates bound the integrated second difference by $CA(1+|\log A|)(1+\lambda^{-2})h^2=o(h^2)$ by (3). This proves (4).

It follows for $m=L-\ell$ and small $L$ that
$$
I(\mu_{a,b})\le \lambda^{-1}+C m/L-c h^2 \tag{5}
$$
with $c>0$, using $\log(1+h^2)\ge h^2/2$.

## 4. Fragmented and distant pieces

Choose a small fixed radius $\delta<1/4$ at each vertex. For a measurable set on the two arms inside that radius, of lengths $a,b$, move each compressed interval $[0,a]$ or $[0,b]$ to its corresponding set by the increasing arclength quantile map. Each map increases distances from zero and does not contract pairwise distances, since the length of a set in an interval is at most the interval length. It takes Lebesgue measure to restricted arclength and so preserves the density integrability needed in (1).

This transport can only decrease energy, strictly unless both arms were already the initial intervals up to null sets. Indeed the torus kernel is strictly decreasing along the positive coordinate axis for small distances, by its log singularity. Thus both same-side image lengths can only improve the comparison. Across arms it is strictly decreasing separately in both positive coordinates near zero. For example the derivative in the first coordinate of the singular term is $-z_1/(2\pi|z|^2)$, dominating the remainder derivative $O(z_1(1+|\log|z||))$ by evenness. For strictness on a displaced arm use its same-side sum length and positivity of the transported density on sets of positive arclength. Denote this transported measure by $\mu$.

Now take any window $D$ of length $L$. If the four vertex neighborhoods together contain less than $L/2$, use normalized arclength on the remaining part. Its energy is at most $\pi^{-1}\log(1/L)+C_\delta$, since only two singular images can coincide away from the vertices. More explicitly the kernel there is bounded above by $C_\delta+\pi^{-1}\log^+(1/|x-y|)$, and a ball of radius $r$ cuts the boundary in length $O(r)$. Integrating this bound by layers gives the estimate, strictly below (3).

Otherwise a vertex contains length $\ell\ge L/8$. Use $\mu$ as just constructed on that portion. If $m=0$, (5) and strictness under transport prove the assertion. If $m>0$, let $\nu$ be normalized arclength on the rest. The same layer bound using all four images gives $I(\nu)\le (2/\pi)\log(1/m)+C$. Moreover
$$
I(\mu,\nu)\le \pi^{-1}\log(1/L)+C_\delta.
$$
Only a continuation of the same arm beyond radius $\delta$ can approach one of the transported points, and there only two singular images matter. For an original point at distance $r$ on the compressed arm of length $a$, the distance after transport to any such exterior point is at least $a-r$ by the unspent arclength. On that arm
$$
a-r=\frac{Ad(1+h^2)(1-x)}{a+r}\ \ge\ c_0 L(1-x).
$$
Use (3) and the corresponding bound with $1+x$ on the other arm. All other interactions are uniformly bounded above, giving the claimed cross estimate.

Finally put $t=m/L\le7/8$. From (3), (5) and these bounds,
$$
I((1-t)\mu+t\nu)-\lambda^{-1}
\le C_\delta t + (2/\pi)t^2\log(1/t)
 - (2/\pi)t(1-t)\log(1/L)<0
$$
for all sufficiently small $L$, uniformly in $t>0$. By (1) this excludes every competitor with a distant remainder, completing the proof.

No explicit value of $L_0$ or classification for longer windows is claimed.
