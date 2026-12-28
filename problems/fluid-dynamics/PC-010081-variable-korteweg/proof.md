# Near-plane-wave amplification for a residual class of nonconstant Euler–Korteweg symbols

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result and quantifiers

Fix $m>0$, $c>0$. Write $A(r)=\sqrt{r k(r)}$ for $r>0$. Consider the space
$$
\mathcal A=\{A\in C^\infty((0,\infty)):\ A>0,\ A(m)=c/2,\quad A^{(j)}(m)=0\ (j=1,2,\ldots)\}
$$
with smooth convergence on compact subsets. **A residual set in this space** has all the following properties simultaneously.

* $A$ is nonconstant on every interval of positive length.
* For every $d\ge2$, $s>1$, carrier $p\in\mathbb Z^d$, prescribed factor $K>1$ and tolerance $\delta>0$, there are a finite time $T$ and a smooth nonvacuum solution of the equation in PC-10081 on $[0,T]$ with
$$
\sup_{0\le t\le T}\inf_{\phi\in\mathbb R}
\|u(t)-\sqrt m\,e^{i(p\cdot x+\phi)}\|_{\mathcal W}<\delta,\qquad
\|u(T)\|_{H^s}>K\|u(0)\|_{H^s},
$$
where $\mathcal W$ has norm $\|\widehat u\|_{\ell^1}$.

Thus the law can be fixed before the factor, tolerance and regularity are specified. The principal dispersion coefficient varies in every neighborhood of the reference density. For $c\ne1$ even $\widetilde k(m)\ne0$. This gives an affirmative existence result for genuinely variable coefficients. The genericity assertion is relative to the specified infinite jet only. It leaves open arbitrary prescribed laws with a nonzero derivative of $A$ of some positive order at $m$.

## 1. Reference solutions

Start in two dimensions with carrier zero. If $A=c/2$ on an interval around $m$, use Giuliani and Scandone, [Theorem 3.1, (3.4)–(3.5)](https://arxiv.org/pdf/2410.21080), at their parameter $\epsilon=1$ and background mass $m/c^2$. For a solution $U$ there,
$$
w(t,x)=c\,U(ct/2,x),\qquad
ic\,w_t=-\tfrac{c^2}2\Delta w+|w|^2w.
$$
The amplification factor can tend to infinity while the distance to the constant orbit of radius $\sqrt m$ tends to zero in $\mathcal W$. Hence the density remains inside the specified interval. Write $w=\sqrt\rho\,e^{i\alpha}$ with a smooth periodic real phase. This lift exists throughout the time interval by continuation from initial data lying in a disk excluding zero. Put $\theta=c\alpha$. Separating real and imaginary parts gives the continuity equation and
$$
\theta_t+\tfrac12|\nabla\theta|^2+\rho=k(\rho)\Delta\rho+\tfrac12 k'(\rho)|\nabla\rho|^2,\qquad k(r)=c^2/(4r).
$$
Thus $u=\sqrt\rho\,e^{i\theta}$ solves the stated wave equation, including the positive sign before $\widetilde k'|\nabla\rho|^2/2$ in its divergence form.

The phase change respects the growth estimate. After rotation to the positive real axis and division by $\sqrt m$ the map is locally
$$
1+z\longmapsto (1+z)^{(1+c)/2}(1+\bar z)^{(1-c)/2}.
$$
An overall phase from the lift is immaterial. The convergent series is Lipschitz at zero for the Wiener norm. Each monomial of degree $j\ge1$ in $z,\bar z$ has $H^s$ norm at most $j^s\|z\|_{\mathcal W}^{j-1}\|z\|_{H^s}$ by the convolution inequality and $\langle\sum k_i\rangle^s\le j^{s-1}\sum\langle k_i\rangle^s$. Apply the series estimate also with $c^{-1}$ to the inverse. The constant Fourier coefficients stay bounded away from zero after centering. This proves two-sided comparability of the full $H^s$ norms with constants independent of the chosen growth factor.

## 2. An open finite-time property in the coefficient

Here is the stability argument needed to pass from the locally constant case to a single variable law. Local existence and uniqueness for positive irrotational data on the torus are from Berti, Maspero and Murgante, [Theorem 1.1 and (1.3)](https://arxiv.org/pdf/2007.11275). We give the coefficient estimate since continuous dependence on initial data alone would not justify this passage.

Set
$$
a(r)=\int_m^r A(q)\,dq/q,\quad \psi=\theta+i a(\rho),\qquad
\psi_t+\tfrac12\nabla\psi\cdot\nabla\psi+i A(\rho)\Delta\psi+\rho=0.
$$
The dot product here is bilinear. The identity follows from continuity and $A a'=k$, $A a''+(a')^2/2=k'/2$. Recover $\rho$ by the smooth local inverse $a^{-1}(\Im\psi)$. On a slightly enlarged compact positive density interval the inverse and all needed derivatives vary continuously with $A$ by strict monotonicity.

Fix a smooth reference solution $(\psi_0,A_0)$ on $[0,T]$ with densities in the interior of that interval. Keep the initial $\rho,\theta$ fixed. For an even integer $N=2h>\max(6,s+2)$ let $Y=\psi-\psi_0$, $Z=\Delta^h Y$, and let $\eta$ denote the $C^{N+3}$ distance of the laws $A,A_0$ there. While $\|Y\|_{H^N}$ is smaller than a fixed small constant, subtraction and differentiation give
$$
Z_t+v\cdot\nabla Z+i A\Delta Z+i(\nabla a+2h\nabla A)\cdot\nabla Z=F,\qquad
\|F\|_2\le C(\|Y\|_{H^N}+\eta),
$$
with $v=\nabla\theta$ and the unmarked coefficients at the perturbed solution. Indeed the term with one derivative on $A$ in the commutator is $2h\nabla A\cdot\nabla\Delta^h\psi$. In the quadratic term the two end terms combine to $\nabla\psi\cdot\nabla\Delta^h\psi$. All remaining differentiated products have at most $N$ derivatives on one factor and at most $N+2$ in total. Their differences have the indicated bound by Sobolev multiplication and smooth composition, putting the highest factor in $L^2$ and the others in $L^\infty$ in dimension two. Coefficient differences multiplying derivatives of the fixed smooth solution cost at most $C(\|Y\|_{H^N}+\eta)$ as well.

The weight $M=\rho A^{2h-1}$ satisfies
$$
\nabla(MA)=M(\nabla a+2h\nabla A).
$$
Thus in the energy $\int M|Z|^2$ the imaginary terms together have zero real contribution by integration by parts. The time derivative of $M$ and $\operatorname{div}(Mv)$ are bounded by the bootstrap assumption and the equations. Adding $\|Y\|_2^2$ gives an equivalent squared $H^N$ norm $E$ with $E'\le C(E+\eta^2)$, since the undifferentiated equation costs at most two derivatives. Initially $E=O(\eta^2)$. Gronwall closes the estimate through $T$ for sufficiently small $\eta$, with no uniformity in $T$ required.

For clarity about continuation, at every higher even order $L$ the same weighted computation on a single solution gives $E_L'\le C_L(1+E_L)$ with constants controlled by the bounded low norm, positive density range and finitely many law derivatives. In the remainder of the dispersive commutator, apply the tame product estimate to derivatives of $\nabla^2 A$ and $\nabla^2\psi$ of combined additional order $L-2$ and use the low $W^{2,\infty}$ bounds. The quadratic remainder has the same derivative distribution. These a priori estimates for smooth data and the local existence theorem at arbitrary Sobolev orders give persistence and continuation by the usual high-regularity bootstrap (equivalently the tame high-norm estimate in the local theory). In particular the time derivative is bounded two orders lower, so at a putative finite smooth endpoint the data have smooth limits by using arbitrarily high orders. The reconstructed waves converge in $C_t H^N$ and in $C_t\mathcal W$. Both strict inequalities therefore persist for a neighborhood of the reference law, also for a neighborhood of the exponent by continuity of the endpoint norms.

## 3. One law for all scales

The space $\mathcal A$ is Baire as a $G_\delta$ in a closed affine Fréchet space. Laws constant near $m$ are dense there. Multiply $A-c/2$ by a smooth cutoff vanishing within $\varepsilon$ of $m$ and equal to one beyond $2\varepsilon$, with values in $[0,1]$. The infinite jet condition and Taylor's formula absorb every derivative of the cutoff as $\varepsilon\to0$.

For $j\ge2$ require the two strict inequalities for every $s\in[1+1/j,j]$, with $K=j$ and tolerance $\min(1/j,\sqrt m/4)$. The solutions may depend on $s$. Each such requirement contains a dense open set. Indeed at every locally constant law, Section 1 gives the witnesses, and Section 2 gives product neighborhoods in the law and exponent. A finite subcover of the exponent interval leaves an open law neighborhood. Intersect these dense open sets for all $j$. Also require nonconstancy on each compact interval with positive rational endpoints and positive length. These countably many open dense conditions follow by adding small bumps away from $m$. Baire's theorem proves the assertion.

Finally extend the solutions constantly in the extra coordinates and use $e^{i(p\cdot x-|p|^2t/2)}u(t,x-pt)$. This Galilean transform preserves the Wiener distance to the corresponding orbit and changes full Sobolev norms by factors bounded above and below for fixed $p,s$. The arbitrary factor in the two-dimensional result absorbs them.
