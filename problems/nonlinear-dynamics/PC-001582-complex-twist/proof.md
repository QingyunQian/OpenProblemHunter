# PC-1582 · Rotation annuli near the parabolic fixed point of the quadratic Hénon map

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem.** Let $H(x,y)=(y,x+y^2)$ and $\omega=(\sqrt5-1)/2$. There is an $h>0$ such that for every sufficiently large positive integer $m$ there is a holomorphic embedding
$$
 \phi_m:\{z\in\mathbb C/\mathbb Z:|\operatorname{Im}z|<h\}\longrightarrow\mathbb C^2
$$
with
$$
 H^{2m}\circ\phi_m(z)=\phi_m(z+\omega),\qquad
 \sup_z\|\phi_m(z)\|=O(1/m).
$$

I use the finite strip in the Physics Commons formulation. The argument combines two facts. A nonsingular complex cubic has compact loops avoiding all its punctures, and scaling such a loop changes its frequency. Iterating the scaled map **before** making the small-divisor correction yields a twist of fixed nonzero size. The correction below is holomorphic and needs no real invariant plane.

## 1. A periodic strip of the limiting vector field

Write $V(x,y)=(y^2,x^2)$ and consider the smooth projective cubic compactifying $y^3-x^3=1$. Smoothness follows from the three partial derivatives of $Y^3-X^3-Z^3$. On the affine part, $V$ is tangent and never vanishes. At each of the three points at infinity take $u=1/x$, $v=y/x$, so $v^3=1+u^3$. The component $\dot u=-v^2$ extends and is nonzero there. Thus $V$ extends to a nowhere vanishing holomorphic vector field on this compact connected curve.

For clarity, a nonzero complex period follows directly. The real-time flow of $V$ and that of $iV$ on the underlying real manifold are complete by compactness and commute by holomorphy. In local flow coordinates these are translations in the two coordinate directions. Together they give a holomorphic action of $\mathbb C$. Its orbits are open, so there is one orbit. The stabilizer is discrete by local invertibility, and the quotient is compact, hence the stabilizer is a lattice. This also gives the elliptic parametrization without choosing any special function.

Choose a primitive lattice vector $P\ne0$. In the quotient choose a translate of its straight closed line that misses the three points at infinity. Such translates are parametrized by a transverse circle with at most three forbidden values. A sufficiently narrow closed strip about this line, in the coordinate with period $1$ along $P$, still misses the punctures and is embedded modulo this one period. This gives a holomorphic periodic curve $\gamma$ on a neighborhood of the closed strip with
$$
 \gamma'=P V(\gamma),\qquad \gamma_y^3-\gamma_x^3=1.
$$

Define
$$
 s(I)=(1+2I/P)^{1/2},\quad s(0)=1,\qquad \chi(z,I)=s(I)\gamma(z).
$$
On a small complex disk about zero this is a holomorphic symplectic chart. Indeed
$$
 \det(\partial_z\chi,\partial_I\chi)
 =sPs'\det(V(\gamma),\gamma)=1.
$$
The value of $y^3-x^3$ is $s^3$, determining $s$ locally near 1, after which the embedded strip determines $z$. This gives injectivity on the product. By homogeneity the complex flow of $V$ for time $\tau$ in the chart sends $(z,I)$ to $(z+\tau s(I)/P,I)$ as long as the translation path stays in the chart.

## 2. Iterates with a fixed twist

Let $D_t$ denote scalar multiplication by a nonzero complex $t$. The scaled square is
$$
 G_t=D_t^{-1} H^2 D_t,\quad
 G_t(x,y)=(x+t y^2,\ y+t(x+t y^2)^2)=\mathrm{id}+tV+O(t^2).
$$
It preserves $dx\wedge dy$ exactly. Set $t_m=P\omega/m$. On a slightly smaller strip and disk consider
$$
 F_m=\chi^{-1}G_{t_m}^{\,m}\chi,\qquad
 F_*(z,I)=(z+\omega s(I),I).
$$
Then $F_m\to F_*$ in holomorphic $C^2$ there, with error $O(1/m)$.

Here are the domain and error details. First shrink the strip by a positive margin. Shrink the disk so $|\operatorname{Im}(\omega s(I))|$ is less than half that margin. All flow segments with time $\lambda P\omega$, $0\le\lambda\le1$, from the resulting compact domain lie strictly inside the chart. In a bounded neighborhood of these segments the scaled step has local error at most $C/m^2$ against one time-$P\omega/m$ step by Taylor expansion. Its derivative has norm at most $1+C/m$ there. As long as the numerical orbit stays within a fixed small tube of the exact one, the errors obey $e_{j+1}\le(1+C/m)e_j+C/m^2$ with $e_0=0$. The resulting $O(1/m)$ bound up to $m$ closes the tube condition for all sufficiently large $m$. Apply the chart inverse at the end and lift the angular difference by its unique small representative. Cauchy estimates on a further fixed shrink give the asserted derivative bounds. In particular each map has a degree-one lift close to the displayed lift of $F_*$. Its limiting angular derivative with respect to action at $I=0$ is
$$
 \sigma=\omega/P\ne0.
$$

In the cylinder chart the maps have determinant one and preserve the integral of $I\,dz$ on every closed loop in the smaller domain. To see the latter, $G_{t_m}^{\,m}$ preserves $dx\wedge dy$ on all of $\mathbb C^2$, so its pullback of $y\,dx$ minus $y\,dx$ is exact there. Also $\chi^*(y\,dx)-I\,dz$ is closed. Its integrals over a loop and the image loop agree since these have equal winding in the larger product chart. Subtracting gives the assertion. This period argument avoids assuming a global generating function for the chart.

## 3. Holomorphic correction at fixed frequency

Here is a proof of the local persistence statement used for $F=F_m$. In a fixed neighborhood of the zero section over a strip assume that $F$ is sufficiently $C^2$ close to $F_*$, has determinant one and preserves the above loop integrals. No conjugation or reality condition is imposed. We solve
$$
 F(K)=K_+,\qquad K(z)=(z+u(z),v(z)),\qquad f_+(z)=f(z+\omega),
$$
for periodic $u,v$. Write $\|\cdot\|_r$ for supremum norm on $|\operatorname{Im}z|<r$, and $\langle\cdot\rangle$ for period average. Work inside the available domain with a fixed spare margin for the image of $K$.

**Difference equation.** If $g$ has zero mean, $q_+-q=g$ has a unique zero-mean solution with
$$
 \|q\|_{r-d}\le C d^{-2}\|g\|_r,\qquad 0<d<\min(1,r).
$$
In fact for the integer $p$ nearest $k\omega$, the nonzero integer $p^2+pk-k^2$ has absolute value at least one. Factoring with the conjugate root gives $|k\omega-p|\ge1/(3|k|)$ for $k\ne0$. Thus $|e^{2\pi i k\omega}-1|\ge4/(3|k|)$. Divide the nonconstant Fourier coefficients by these divisors and sum using $\sum_{k\ge1}k e^{-2\pi kd}=O(d^{-2})$.

**Triangularization.** Start with $K=(z,0)$ and maintain $C^1$ closeness to it. On a current strip of width $r$ put
$$
 E=F(K)-K_+,\qquad \epsilon=\|E\|_r,\quad
 K'=(a,b)^T,\quad
 M=\begin{pmatrix}a&0\\ b&1/a\end{pmatrix},\quad
 A=M_+^{-1} DF(K) M,\quad f=M_+^{-1} E.
$$
The frame and inverse are uniformly bounded. Let $S=A_{12}$. For sufficiently small fixed closeness tolerances, $S$ is uniformly bounded and $|\langle S\rangle|\ge|\sigma|/2$ by continuity. Differentiating the residual gives $A e_1=e_1+M_+^{-1}E'$. By Cauchy estimates and $\det A=1$,
$$
 \left\|A-\begin{pmatrix}1&S\\0&1\end{pmatrix}\right\|_{r-d}
 \le C\epsilon/d
$$
for small $\epsilon/d$. Indeed $A_{22}=(1+S A_{21})/A_{11}$.

**Mean obstruction.** Write $E=(E_1,E_2)^T$. Exactness on the real parameter loop, which may take complex values, gives
$$
 0=\langle(v_++E_2)(a_++E_1')-v_+a_+\rangle
  =\langle f_2+E_2 E_1'\rangle .
$$
The second equality uses integration by parts and $f_2=a_+E_2-b_+E_1$. Hence $|\langle f_2\rangle|\le C\epsilon^2/d$. This quadratic cancellation is essential when the perturbation is complex.

**Update.** Solve successively
$$
 \eta_+-\eta=f_2-\langle f_2\rangle,\qquad
 \xi_+-\xi=f_1+S\eta .
$$
Choose the constant of the first solution so that $\langle f_1+S\eta\rangle=0$, possible by the twist bound. Take $\xi$ of mean zero. The difference estimates yield
$$
 \|\eta\|_{r-d}\le C d^{-2}\epsilon,\quad
 \|\xi\|_{r-2d}\le C d^{-4}\epsilon.
$$
For $W=(\xi,\eta)^T$ set $\Delta=MW$ and replace $K$ by $K+\Delta$. The residual to first order, multiplied by $M_+^{-1}$, is $f+AW-W_+$. Its triangular part equals $(0,\langle f_2\rangle)^T$ and the error from triangularization is at most $C d^{-5}\epsilon^2$ on the strip of width $r-2d$. Taylor's remainder from $F$ is bounded by $C d^{-8}\epsilon^2$ as long as the update stays in the fixed domain. Hence
$$
 \|\Delta\|_{C^1,r-3d}\le C d^{-5}\epsilon,\qquad
 \epsilon_{\rm new}\le C d^{-8}\epsilon^2
$$
on width $r-3d$.

**Convergence.** Choose $d_j=d_0 2^{-j}$ with $0<d_0<\min(1,r_0/12)$ for a fixed initial width $r_0$. All constants above can be chosen uniformly within the fixed $C^1$ tolerances and domain margins. With $B\ge\max(1,Cd_0^{-8})$, the recurrence gives
$$
 B\,2^{8(j+2)}\epsilon_{j+1}\le
 (B\,2^{8(j+1)}\epsilon_j)^2 .
$$
For $B2^8\epsilon_0$ sufficiently small all required smallness conditions hold by induction. In particular the sum of the $C^1$ updates is bounded by a constant times $\sum_j 2^{5j}\epsilon_j$, tending to zero with $\epsilon_0$. This keeps the angular derivative near one, all images inside their margins, and the average twist away from zero. The limiting strip has positive width. The limit solves the equation there. For $\|u'\|<1$ the angular lift is injective on the convex strip by integrating on a segment. Equivariance then gives injectivity modulo integers. Its local inverse is holomorphic, so the graph is an embedding.

## 4. Return to the polynomial

For $F_m$ the initial defect is $O(1/m)$, while the twist and strip margins used in Section 3 are fixed. Thus for every sufficiently large $m$ we obtain $K_m$ on a common strip. Take
$$
 \phi_m=D_{t_m}\circ\chi\circ K_m .
$$
This is an embedding with the required conjugacy by the definition of $F_m$. Boundedness of $\chi$ on the compact working neighborhood gives the size estimate. The proof establishes existence for an iterate as requested. It does not require $H$ itself to preserve this particular annulus or give an effective smallest iterate.

## Context

[Hénon maps, a list of open problems](https://amj.math.stonybrook.edu/html-articles/Files-2015-2024/23-70/index.html), Question 17 and its preceding discussion, already identifies the cubic Hamiltonian and the obstacle to real-plane KAM. [Villanueva's parameterization method](https://web.mat.upc.edu/jordi.villanueva/publications/param_maps.pdf) provides background on exact symplectic invariant tori. Here the loop lies off the punctures of the compactified cubic, the complex scale sets a real rotation of a long iterate, and the zero-mode and twist estimates are proved directly for a complex chart. The conclusion concerns the finite annular domain explicitly specified by PC-1582.

[Krikorian's related work on quadratic Hénon maps](https://arxiv.org/abs/2511.01044) treats exotic rotation domains and, in the dissipative case, attracting Herman rings. Our map has determinant $-1$ and a single fixed point at zero, with a square tangent to the identity. The annuli here lie in the conservative problem for this fixed polynomial. No attraction is asserted.
