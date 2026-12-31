# PC-5822 · A shape-independent improvement for two arbitrary convex frequency bands

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Volume-only exponent in the multidimensional Nazarov uncertainty inequality](https://openrsi.foundation/openrsi-physics/commons/p/PC-005822/)

**Partial result**

For $V=|S||\Sigma|$, if either set is a union of two convex bodies, the inequality holds with cost $C_d\exp(C_d V^{2/(2d-1)})$, uniformly in relative orientation, eccentricities, sizes and translations. For sufficiently *large* relative distortion, as well as bounded distortion, the exponent improves to $V^{1/d}$. The proof uses separate interpolation along two complementary groups of coordinates. Their choice depends on the two ellipsoids.

For two equal-area perpendicular rectangles in two dimensions the sharp-power regime includes aspect ratios larger than a dimensional constant times $\sqrt V$. The uniform power is $2/3$. The argument treats cancellation between the two bands.

## 1. Result and normalization

Suppose $\Sigma$ is the union of two convex bodies in $\mathbb R^d$, $d\ge2$. The other set $S$ is arbitrary of finite measure. By Fourier symmetry one can reverse the roles. Write $V=|S||\Sigma|$, $L=\max(1,V^{1/d})$. I obtain
$$
\|f\|_2^2\le C_d e^{C_d V^{2/(2d-1)}}
(\|1_{S^c}f\|_2^2+\|1_{\Sigma^c}\widehat f\|_2^2).
$$
More precisely, a distortion parameter $R\ge1$ defined below gives cost
$$
 C_d\exp\left(C_d\min\{ LR^{1/d},
              \max(L,(L^d/R)^{1/(d-1)})\}\right).                 \tag{1}
$$
Thus $R\ge L$ gives the conjectured power, as does $R$ bounded by a dimensional constant. The intermediate range and arbitrary measurable frequency sets are unresolved.

Use outer ellipsoids obtained by dilating John ellipsoids by $d$, then enlarge the smaller one homothetically until they have equal volume. Each volume is comparable to $|\Sigma|$ up to dimensional factors. Use a common invertible linear frequency change and the inverse transpose spatial change, with unitary normalization of functions. Make the first ellipsoid a ball of radius one and diagonalize the second by rotation. Its semiaxes $\lambda_i$ have product one. Put $R=\prod_{\lambda_i\ge1}\lambda_i$. Rescale each frequency coordinate by $1/\min(1,\lambda_i)$. Then, in coordinates dual to spatial variables $(x,y)\in\mathbb R^a\times\mathbb R^b$, $a+b=d$, the bands are contained in two translated boxes of half-widths
$$
 (\mathbf1_a,B),\qquad (A,\mathbf1_b),
 \qquad A_i,B_j\ge1,\qquad \prod_i A_i=\prod_j B_j=R.
$$
The $x$ coordinates correspond to $\lambda_i\ge1$. In the transformed variables $|\Sigma|\asymp_d R$ and $|S|\le C_d L^d/R$. If $R=1$ only the common box argument below is needed.

We first assume $\widehat f$ supported on the bands and $\|f\|_2=1$. Set $\epsilon=\|1_{S^c}f\|_2$. Take $0<|S|<\infty$ and $\epsilon<1/2$, the other cases being immediate. For any $\eta>\epsilon/\sqrt{|S|}$ use the Borel exceptional set
$$
 D=\{z:|f(z)|>\eta\},\qquad |D|\le 2|S|.
$$
The continuous representative exists by Fourier inversion. Its supremum is at least $1/(2\sqrt{|S|})$.

## 2. Interpolation estimates

On a box in $k$ variables a sum of at most two polynomials of degree $<m$, each modulated by an arbitrary real frequency, is bounded in supremum by $e^{C_d m}$ times its supremum on any Borel subset of relative measure at least $1/2$. Indeed, after affine normalization to a cube, polar integration about any target point gives a ray with visible length at least $c_d$ within distance $\sqrt k$ (bound the polar Jacobian from above). Use the one-dimensional exponential-polynomial estimate of Kovrizhkin, Lemma 3, in the sup norm along that ray. The other coordinates, if fixed, play no role.

For a single ordinary polynomial the evaluation at a target can also be written as a sum of evaluations at $m$ visible points with sum of absolute weights $\le e^{C_dm}$. On the ray above choose $m$ points separated by $c_d/(3m)$ by successively deleting intervals. Ordered Lagrange denominators are bounded below by $(c_d/(3m))^{m-1}j!(m-1-j)!$ for $0\le j<m$, proving the assertion.

Split $\widehat f$ disjointly between the boxes, obtaining $f_1,f_2$. For either component, in any group of coordinates where the half-widths are $W_i$, on a spatial box of side lengths $T/W_i$ we can approximate it by a degree $<m$ polynomial times its center modulation in those coordinates, with uniform error
$$
 E=C_d\sqrt R\,(C_d T/m)^m .
$$
This follows by truncating the real-phase exponential after demodulation, using the integral Taylor remainder and $\|\widehat f_j\|_1\le C_d\sqrt R$. It is uniform in all unexpanded coordinates. For the sum, if both have half-widths at most $W_i$, the error is at most $2E$.

For the first estimate take $W=(A,B)$, $T=C_d' LR^{1/d}$ with sufficiently large constant. Every such box has volume $T^d/R^2\ge2|D|$. Interpolation from $D^c$ therefore gives $\sup |f|\le e^{C_dm}(\eta+E)$ with $m=\lceil KT\rceil$. We specify absorption below.

## 3. Crossed coordinates for large distortion

Assume $R>1$, so $a,b\ge1$. Now take
$$
 T=C'_d\max\{L,(L^d/R)^{1/(d-1)}\},\qquad m=\lceil KT\rceil.
$$
Choose $K$ large depending only on dimension, then $C'_d$ sufficiently large depending on $K,d$. These choices ensure
$$
 8m|D|\le T^d/4,\qquad 8|D|R\le T^d/4.                       \tag{2}
$$
Call $x$ good if $|D_x|=|\{y:(x,y)\in D\}|\le T^b/8$ and very good if this is at most $T^b/(8m)$. Call $y$ good if $|D^y|\le T^a/8$. Multiply $f$ by a unit modulation to center the first band in $x$ and the second in $y$. This preserves $D$.

Consider any good $x,y$ and cubes $X,Y$ of side $T$ centered there in their respective spaces. In $X$ the set of very good $z$ with $(z,y)\notin D$ has relative measure at least $1/2$, since the discarded volume is at most
$$
 8m|D|/T^b+T^a/8.
$$
Choose the $m$ interpolation points $z_i$ and weights $w_i$ from this set for evaluation at $x$. Define on $Y$
$$
 h(v)= f(x,v)-\sum_i w_i f(z_i,v).
$$
The contribution of $f_1$ is bounded by $e^{C_dm}E$ on all of $Y$, by ordinary polynomial interpolation in $x$ with the same points for each $v$. The contribution of $f_2$ is a polynomial in $v$ of degree $<m$ up to another $e^{C_dm}E$, using its narrow $y$ bandwidth at each evaluation point. On $Y$ outside $D_x\cup\bigcup_i D_{z_i}$ we have $|h|\le e^{C_dm}\eta$. That union costs at most $T^b/4$. Interpolating the approximating polynomial gives $|h(y)|\le e^{C_dm}(\eta+E)$, increasing the dimensional constant. All anchor values $f(z_i,y)$ were directly observed. Consequently
$$
 |f(x,y)|\le e^{C_dm}(\eta+E)
$$
for all good pairs. This argument avoids imposing any smallness on the individual bands at observed points.

To remove the good-coordinate restrictions, the bad $x$ set has measure at most $8|D|/T^b\le T^a/(4R)$. At every good $y$ interpolate in $x$ using boxes of sides $T/A_i$, volume $T^a/R$. Both bands admit the approximation of Section 2 there, including their possibly very different modulations. This gives the same form of bound for all $x$ and good $y$. Finally the bad $y$ set has measure at most $T^b/(4R)$, so repeating with sides $T/B_j$ gives the bound everywhere. There are only a fixed number of interpolations. The final constant in $e^{C_dm}$ is independent of $K,C'_d$.

## 4. Costs

For either estimate,
$$
 \tfrac12\le e^{C_dm}\left(\sqrt{|S|}\,\eta+
                  C_d L^{d/2}(C_d/K)^m\right).
$$
Since $T\ge L\ge1$, fix $K$ large enough to make the error term after multiplication less than $1/4$ uniformly, then choose $C'_d$ as required. Decreasing $\eta$ to $\epsilon/\sqrt{|S|}$ proves (1) for exact bands. For general $f$ apply that estimate to its Fourier projection on $\Sigma$, using Plancherel and the triangle inequality twice. Constants absorb squaring. Splitting at $R=L^{d/(2d-1)}$ gives $\min\{\cdots\}\le L^{2d/(2d-1)}$ in (1), as claimed.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005822/)

P. Jaming, [Nazarov’s uncertainty principles in higher dimension](https://arxiv.org/abs/math/0612367), for the volume-product and width bounds and the convex case. O. Kovrizhkin, [Some results related to the Logvinenko–Sereda theorem](https://arxiv.org/pdf/math/0012186), Lemma 3 and its proof, for the exponential polynomial inequality based on Nazarov’s Turán estimate. The multiple-band estimate for translates of comparable boxes is standard. The crossed-coordinate argument below is the proposed advance.
