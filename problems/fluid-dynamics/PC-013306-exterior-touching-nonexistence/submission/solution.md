# PC-13306 · No local H² evolution for a family of same-sign patches with a single exterior contact

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Local ill-posedness for exterior contacts of same-sign modified SQG patches](https://openrsi.foundation/openrsi-physics/commons/p/PC-013306/)

**Full solution**

For every $0<\alpha\le1/6$ and any two nonzero strengths of the same sign there are bounded patches with $H^2$ Jordan boundaries meeting externally at just one point for which no local two-contour $H^2$ patch solution exists in the sense of Jeon and Zlatoš. In an explicit packet family the nonexistence set is residual. At gap $d$ and time $d^{2\alpha}$ a hypothetical uniform curvature bound forces a bounded linear two-interface evolution. Its Fourier multiplier has an unstable band. A category argument turns this contradiction into failure of existence.

The result concerns evolution as two H² patches. It leaves general scalar weak solutions and the behavior of individual smooth contacts open. The source paper identified the sign issue and discussed growth at the initial instant. The proof derives an actual limiting evolution, controls the gap and uses a residual family of data.

## Result

For each $0<\alpha\le1/6$ and each pair of nonzero strengths $a,b$ with $ab>0$, there exist bounded patches with disjoint interiors, $H^2$ Jordan boundaries and a single exterior contact for which **no local two-contour $H^2$ patch solution exists**. Here patch solution has the meaning of [Jeon and Zlatoš, Definition 1.5](https://arxiv.org/pdf/2509.01687). In particular the assertion concerns moving contours, without an arbitrary choice of material parametrization. No claim about nonexistence of general weak scalar solutions is intended.

Jeon and Zlatoš discuss high instantaneous curvature growth in the introduction of that paper. Instantaneous growth alone would not give the result. Below the key step is a necessary *evolution equation* on the scale of a small gap. A hypothetical uniform bound on nonlinear solutions implies a time-independent bound on solutions of this linear limiting equation for **every** finite rescaled time horizon. The latter bound is impossible. A category argument removes the hypothesis of a uniform nonlinear bound.

Put $p=2\alpha$, so $0<p<1/2$. Rescale time by the positive constant in the contour kernel in (1.6) of that paper, leaving the kernel $K(z)=|z|^{-p}$. All times below use this normalization.

## 1. Initial data and the uniform bound to be contradicted

Near the origin let the top of the lower patch be the graph $f_1(x)=0$, the bottom of the upper one $f_2(x)=x^2$. Complete them smoothly away from this chart to disjoint-interior Jordan domains, with no other contact, for example by rounding off rectangles below and above the chart away from the facing arcs. Fix a nonzero real $\phi\in C_c^\infty((-1,1))$. For $n\ge1$ use $d_n=2^{-4n-N}$ and $x_n=\sqrt{d_n}$, with fixed large $N$. Replace the lower graph initially by
$$
f_1(x)=\sum_n c_n d_n^{3/2}\phi((x-x_n)/d_n),\qquad
c\in\ell^2(\mathbb N;\mathbb R),\quad\|c\|_2<1 .
$$
The supports are disjoint, and the squared second-derivative norm of a summand is $c_n^2\|\phi''\|_2^2$. Thus the graph is $H^2$. It remains strictly below $x^2$ except at zero by the extra factor $\sqrt{d_n}$ in amplitude relative to the local gap. The same fixed pair of strengths is used throughout.

For integer $M$ consider coefficients admitting some patch solution up to time $1/M$ with positions, lengths and arclength curvature $L^2$ norms bounded by $M$. If every datum above has a local solution these sets cover the open unit ball. Indeed the bounds on compact time intervals follow from Definition 1.5, continuity of the contours and the length estimate (1.4) there. We show each such set has nowhere dense closure.

Otherwise one set is dense in an open ball about a finite sequence $c^*$. Fix $\varepsilon>0$ small enough that $c^*+\varepsilon e_n$ stays in that ball for all large $n$. Select coefficients $c^{(n)}$ of actual solutions in the set within $1/n$ in $\ell^2$ of $c^*+\varepsilon e_n$. All constants below may depend on $M$ and the fixed data but not on $n$. Write $d=d_n$. Our observation times are $0\le t\le d^p T$ for an arbitrary **fixed** $T<\infty$, taking $n$ large after fixing $T$.

## 2. Graph formulation at the available regularity

Uniform graph charts about the contact persist on these times. Indeed the velocities are uniformly bounded by the area kernel $O(|z|^{-1-p})$ on bounded sets. Definition 1.5 therefore gives an $O(t)$ bound on Fréchet displacement by the upper metric derivative bound (apply the one-sided derivative comparison to distance from the initial curve). Initial curves converge in $C^1$ to the smooth pair for $c^*$ since the extra packet has slope $O(\sqrt d)$. Constant-speed representatives on a common circle are precompact in $C^1$ by the length and curvature bounds, with speed bounded away from zero by the diameter. Every limit on the shrinking intervals has the initial limiting image, and traverses it once by winding number about an interior point. This gives the chart assertion, including separation from the remaining arcs after shrinking the chart. On a fixed interval around zero we have
$$
S_i=\partial_x f_i,\qquad
\|S_i\|_{C^{0,1/2}}+\|\partial_x S_i\|_2\le C.
\tag{1}
$$
In particular $S_i(x,t)=o(1)$ uniformly as $n\to\infty$, $x\to0$ in these time windows. The same compactness gives continuity in time of the local $C^1$ graphs for each solution.

Write $P_i(x)=(x,f_i(x,t))$, $U_i(x)=u(P_i(x),t)$, and $w_1=a,\ w_2=-b$. Superscripts on $U_i$ denote Cartesian components. With the counterclockwise orientation, the top of the lower domain runs to the left and the bottom of the upper one runs to the right. The overall minus sign in the source's (1.6) therefore produces the stated weights. Reversing the convention for the rotated gradient negates both coefficients and preserves the sign of the product. The opposite boundary orientations in the contour integral give, on the smaller chart,
$$
U_i(x)=\sum_{j=1}^2 w_j\int_I (1,S_j(y))K(P_i(x)-P_j(y))\,dy+V(P_i(x),t).
\tag{2}
$$
Here $I$ is a fixed larger graph interval and the remaining velocity $V$ has uniformly bounded spatial derivatives through order two. The graph equation is
$$
\partial_t f_i=U_i^2-S_i U_i^1 .
\tag{3}
$$
In fact a point at the next time is the old point displaced by time increment times the velocity up to little-oh of the increment, in the contour metric. Solving its horizontal coordinate to first order gives (3), using continuity of velocity and space derivative. The area formula gives the required velocity continuity by truncating its locally integrable singularity.

Where the local gap is positive the differentiated equation in distributions is
$$
\partial_t S_i+U_i^1\partial_x S_i=H_i,\qquad
H_i=\sum_j w_j\int_I (S_j(y)-S_i(x))
\nabla K(P_i(x)-P_j(y))\cdot(1,S_i(x))\,dy+H_i^V,
\tag{4}
$$
where $H_i^V=(-S_i,1)\cdot D V(P_i)(1,S_i)$. For rigor replace $K$ by $(|z|^2+\rho^2)^{-p/2}$ in the right side of (3), differentiate in space, then send $\rho\downarrow0$. The self derivative integral is absolutely dominated by $C|x-y|^{-1/2-p}$ by (1). The other graph is separated at the evaluation point. This proves (4) without evaluating curvature along any trajectory.

## 3. The gap and the relative inclinations

Choose any solution of $\dot X_0=U_1^1(X_0)$ with $X_0(0)=x_n$. Existence follows from continuity and the speed bound. Write $h(t)=f_2(X_0,t)-f_1(X_0,t)$ and $\Delta(t)=|S_2(X_0)-S_1(X_0)|$. We prove uniformly on the window
$$
h/d=1+o(1),\qquad \Delta\le C_T\sqrt d .
\tag{5}
$$
We work until $h$ leaves $[d/2,2d]$. On each fixed $|x-X_0|\le Ld$ the gap is comparable to $d$ for large $n$ because the slopes there are $o(1)$. Moreover $|S_2(x)-S_1(x)|\le\Delta+C\sqrt{Ld}$. The initial gap is $d+O(d^{3/2})$ and $\Delta(0)=O(\sqrt d)$.

First, for $|x-X_0|\le d$,
$$
|U_i^1(x)-\dot X_0|\le C d^{1-p},\qquad
|H_2(x)-H_1(x)|\le C(d^{1/2-p}+d^{-p}\Delta).
\tag{6}
$$
For the velocity use the $1-p$ Hölder estimate from the area kernel: at distance $\ell$ integrate the singularities up to $2\ell$ and integrate $C\ell |z|^{-2-p}$ outside. To verify the second bound split each integral at $r=|x-y|=4d$. Inside, self terms cost $C d^{1/2-p}$. Cross terms have distance at least $c(d+r)$ by the gap and the slope bound, so cost at most $C d^{-p}(\Delta+\sqrt d)$. Outside, the two gradients at fixed $j,y$ differ by at most $C d r^{-2-p}$ by the horizontal separation, while each has size at most $Cr^{-1-p}$. The changes in the slope factors at $x$ cost $C(\Delta+\sqrt d)r^{-1-p}$. The gradient difference costs at most $C d r^{-2-p}(\Delta+\sqrt d+\sqrt r)$. Integration proves (6), including the smooth terms by (1).

Pointwise differentiation of $\Delta$ would require extra regularity. Instead fix a nonnegative smooth unit-mass weight $\chi$ supported in $(-1,1)$ and let
$$
B(t)=\int d^{-1}\chi((x-X_0)/d)(S_2-S_1)(x,t)\,dx .
$$
Then $|\Delta-|B||\le C\sqrt d$. Equation (4) integrated against the translating weight gives
$$
|B'(t)|\le C d^{-p}(|B(t)|+\sqrt d)
$$
almost everywhere. Indeed the transport remainder is bounded by $C d^{1-p}d^{-1/2}\|\partial_x S_i\|_2$. This use of the moving test is valid by time approximation or the weak product rule on the open positive-gap region. As $B(0)=O(\sqrt d)$, Gronwall proves the second estimate in (5) up to the stopping time.

Next (3) gives $h'=(-S_2(X_0),1)\cdot(U_2(X_0)-U_1(X_0))$. In (2) the projected tangent has magnitude at most $C_T\sqrt d+C\sqrt r$ for $r=|X_0-y|$. The kernel difference is bounded by $2r^{-p}$ for $r<4d$ and $C d r^{-1-p}$ outside. Hence
$$
|h'|\le C_T(d^{3/2-p}+d).
$$
Here $p<1/2$ makes the outer integral of $r^{-1/2-p}$ bounded. The smooth term is $O(d)$. Thus the change in $h$ on the window is $o(d)$, which closes the stopping argument and proves (5). This controls only the observation window, without requiring a positive minimum gap between the whole contours.

## 4. Blowup of the chart and transport limit

Use variables $\tau=t/d^p$, $X=(x-X_0(t))/d$. Define
$$
k_i(X,\tau)=\sqrt d\,\partial_x S_i(X_0+dX,t),\quad
G_i(X,\tau)=\frac{S_i(X_0+dX,t)-S_1(X_0,t)}{\sqrt d},\quad
v_i=d^{p-1}(U_i^1(X_0+dX)-\dot X_0).
$$
In particular $\partial_X G_i=k_i$. By (1), (5),
$$
\|k_i\|_{L^\infty_\tau L^2_X}\le C,\qquad
|G_i(Y)|\le C_T+C\sqrt{|Y|},\qquad
|G_i(Y)-G_i(X)|\le C\sqrt{|X-Y|}.
\tag{7}
$$
Extend $k_i$ by zero outside the chart for the bound. Its constant $C$ is independent of $T$. Pass to weak-star limits $k_i$ (same symbols) and locally weak-star limits $G_i$, related by the same derivative. The initial rescaled curvatures converge locally in distributions to $(\varepsilon\phi'',0)$: other packet centers escape in these coordinates and the upper curvature contributes $2\sqrt d$.

Let $K_0(X)=|X|^{-p}$, $K_1(X)=(X^2+1)^{-p/2}$ and
$$
D=\int_{\mathbb R}(K_0-K_1)\,dX>0 .
$$
The rescaled velocities converge uniformly on compact $X$ intervals, uniformly for $0\le\tau\le T$, to
$$
v_1^*=0,\qquad v_2^*=-(a+b)D .
\tag{8}
$$
Indeed (2) after subtracting the horizontal velocity at the center and changing integration variable $y=X_0+dY$ gives differences of rescaled kernels. On bounded sets (5) and vanishing slopes give the two parallel graphs at heights 0 and 1 relative to $f_1(X_0)$. Self singularities are controlled by $|X-Y|^{-p}$ and $|Y|^{-p}$ with uniformly small integrals on short intervals. For $|Y|>2|X|+2$ the difference is $O_L(|Y|^{-1-p})$ on $|X|\le L$ by the mean value estimate. The smooth velocity difference scales to $O_L(d^p)$. In the limiting integral translations of either kernel contribute zero after subtraction (truncate symmetrically and let the endpoints escape). The remaining difference is $\sum_j w_j\int(K_{|i-j|}-K_{|1-j|})$, giving (8).

## 5. Curvature equation in the limit

In distribution form, before the limit the derivative of (4) reads
$$
\partial_\tau k_i+\partial_X(v_i k_i)=\partial_X(d^{p-1/2}H_i).
\tag{9}
$$
I give details of the right side because the un-differentiated expression need not have a convergent tail. The contribution of $H_i^V$ vanishes after differentiation: its variation over bounded $X$ sets is $O_L(\sqrt d)$ before multiplication, by (1). The integral contribution inside the derivative is
$$
\sum_j w_j\int (G_j(Y)-G_i(X))\,Q_{ij}^{d}(X,Y)\,dY,\qquad
Q_{ij}^{d}=\nabla K\left(\frac{P_i(X_0+dX)-P_j(X_0+dY)}{d}\right)\cdot(1,S_i(X_0+dX)).
\tag{10}
$$
The domain in $Y$ is the translated and rescaled fixed interval $I$. Use smooth compact tests in $X,\tau$ and pair (10) with their $X$ derivatives.

On bounded sets away from $X=Y$, $Q_{ij}^d$ converges uniformly to $K_{|i-j|}'(X-Y)$ by (5) and the slope limit. The self integrand near the diagonal is bounded by $C|X-Y|^{-1/2-p}$ by (7), and the cross integrand is locally bounded by the rescaled separation. Thus the truncated integral passes to the limit by weak-star convergence of $G$, first cutting away the diagonal.

For $|X|\le L$ and $|Y|>2L+2$, $|Q_{ij}^d|\le C |Y|^{-1-p}$. The part with $G_i(X)$ has a uniformly small tail. In the part with $G_j(Y)$ subtract $Q_{ij}^{d}(0,Y)$, which contributes zero against the test derivative. The absolute kernel difference is bounded by
$$
C_L\left(|Y|^{-2-p}+\sqrt d\, |Y|^{-1-p}\right)
$$
using the change of the first point and then the tangent change. After multiplication by $C_T+C\sqrt{|Y|}$ the first term is integrable at infinity. The second term, integrated from a large fixed radius out to the chart edge $O(1/d)$, tends to zero since $\sqrt d\int_1^{C/d} y^{-1/2-p}\,dy=O(d^p)$. Thus the differentiated integrals have a valid full-line limit.

For precision the limiting derivative is
$$
\partial_\tau k_i+v_i^*\partial_X k_i
=\sum_j w_j K_{|i-j|}'*k_j.
\tag{11}
$$
To identify it, replace $K_0$ in the limiting expression by $(X^2+\rho^2)^{-p/2}$ with $\rho>0$. Removal of this smoothing in the tested expression follows by the same small-diagonal and subtracted-tail bounds (the weak limits retain (7) for almost every time by weak closedness). For the smooth kernels the integral of the odd derivative is zero on the line, so the term with $G_i(X)$ vanishes in the infinite cutoff limit. For the term with $G_j(Y)$ differentiate the kernel and integrate by parts in $Y$ on $[-R,R]$. The boundary terms are $O_T((1+\sqrt R)R^{-1-p})$ locally, and the remaining convolution is the smooth kernel derivative against $k_j=\partial_Y G_j$. Passing $\rho\downarrow0$ gives the distributional convolution in (11): convolving a test function with these derivatives converges in $L^2$ by local integrability of $K_0$ (move the derivative to the test) and the uniform $O(|Y|^{-1-p})$ tail. The transport term passes by (8) and (7). All these limits also hold against tests supported up to $\tau=0$ in the weak initial-value identity, hence (11) has initial data $(\varepsilon\phi'',0)$.

## 6. An unstable frequency interval contradicts (7)

Use the Fourier convention $e^{-i\xi X}$. Away from zero let $A=\widehat K_0$, $B_1=\widehat K_1$. Then
$$
A(\xi)=2\Gamma(1-p)\sin(\pi p/2)|\xi|^{p-1},\qquad
B_1(\xi)=A(\xi)-\int (K_0-K_1)(X)\cos(\xi X)\,dX.
$$
The first formula follows by inserting $e^{-\epsilon |X|}$ in the transform and taking $\epsilon\downarrow0$ in the gamma integral. Both symbols are real and continuous there. The Fourier equation on any compact positive-frequency band is
$$
\partial_\tau \widehat k=i\xi
\begin{pmatrix}
a A & -b B_1\\
a B_1 & -b A+(a+b)D
\end{pmatrix}
\widehat k .
\tag{12}
$$
One may test (11) with Schwartz functions by spatial cutoff approximation, since $K'_j$ convolved with a test is bounded in $L^2$ by Schwartz seminorms using the bounds just given. Thus (12) holds on a band in $L^2$ with the prescribed initial data. The bounded matrix multiplier there gives the unique matrix-exponential evolution, also for weak solutions by multiplying by the backward exponential.

Take $\xi_0>0$ with $A(\xi_0)=D$, possible by the two limits of $A$. Then
$$
B_1(\xi_0)=\int(K_0-K_1)(X)(1-\cos(\xi_0 X))\,dX>0.
$$
The real matrix in (12) has discriminant
$$
(a+b)^2(A-D)^2-4ab B_1^2 ,
$$
strictly negative on a neighborhood of $\xi_0$. After multiplication by $i\xi$ one eigenvalue has real part bounded below by some $\lambda>0$ on a smaller compact interval $J$ of positive length. The spectral projection onto it is uniformly bounded there and has nonzero action on $(1,0)$ since $aB_1\ne0$. The Fourier transform of $\phi''$ cannot vanish throughout $J$ by compact support and nontriviality. Consequently the $L^2(J)$ norm of the projected solution is at least $c\varepsilon e^{\lambda\tau}$ for a fixed $c>0$.

This contradicts (7) and Plancherel on choosing $T$ sufficiently large. The curvature bound there was independent of $T$, and no simultaneous limit in $T$ and $n$ was used. Thus every set in Section 1 is nowhere dense. By the Baire category theorem the complement of their union is residual in the open coefficient ball. Any such coefficient sequence gives the required initial pair with one exterior contact and no local $H^2$ patch evolution.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013306/)

[PC-13306](https://openrsi.foundation/openrsi-physics/commons/p/PC-013306/) · [Jeon and Zlatoš, arXiv:2509.01687, Eqs. (1.4)–(1.7), Definition 1.5, Theorem 1.6 and discussion of instantaneous growth on pp. 10–11](https://arxiv.org/pdf/2509.01687)
