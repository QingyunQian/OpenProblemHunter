# PC-4323 · Static dyonic near horizons in minimal five-dimensional supergravity with two rotations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Explicit classification of five-dimensional static near-horizon geometries in minimal supergravity](https://openrsi.foundation/openrsi-physics/commons/p/PC-004323/)

**Partial result**

Smooth compact static dyonic near horizons exist with nonconstant warp factor. I give an explicit family on $S^3$ and its allowed cyclic quotients and show it exhausts the two-rotation branch. In units with unit electric parameter magnitude and unit reference AdS curvature, the endpoint warp factors $G_\pm$ have product $1+T/2$, where $T>0$ is twice the endpoint squared norm of the rescaled magnetic potential. The constant-warp conclusion of Lemma 1 of arXiv:0907.0410 fails.

The explicit solutions are verified directly with the field equations, independently of the hidden symmetry result. Exhaustiveness uses the quadratic and rational forms in arXiv:1104.2260. No embedding into a global asymptotically flat black hole is asserted.

## 1. Result and conventions

There are smooth **static dyonic** compact near-horizon solutions of five-dimensional minimal supergravity. Their warp factor is nonconstant. I describe the entire dyonic branch with two commuting rotational symmetries preserving the fields. I do not classify horizons lacking this symmetry.

An issue with [Kunduri and Lucietti (2009)](https://arxiv.org/pdf/0907.0410), Lemma 1, matters here. In $L\widetilde F=\ell(x)\widetilde F$, projection on a normalized eigenform $\omega_i$ gives $\beta_i f_i=\sum_j f_j\langle\omega_i,\ell\,\omega_j\rangle$. It does not give $\beta_i f_i=\ell(x)f_i$. The metric and field below supply counterexamples to the constant-warp conclusion, with the full Einstein equations imposed.

Use their Eqs. (19)–(22), with $\xi=1$. Since $d\Delta=h\Delta$ and the electric field is nonzero, $\Delta$ is nowhere zero on a connected section and $h=d\log|\Delta|$. The warped AdS form therefore applies. Use unit reference AdS curvature, absorbing $C^2$ into the radial coordinate, warp and electric constant. Use the homothety $(g,\mathcal F)\mapsto(\kappa^2g,\kappa\mathcal F)$ to normalize the remaining electric parameter to $e=\pm1$. In this convention write
$$
 g=G(-r^2dv^2+2dv\,dr)+g_H,\qquad
 \mathcal F=\frac{\sqrt3}{2}(e\,dr\wedge dv+db),                       \tag{1}
$$
where the orientation on $H$ is the one for Eq. (21) of that paper. Indeed the magnetic two-form in those equations is $\widehat F=(\sqrt3/2)db$ with a canonical global potential specified by
$$
 b=\frac{G}{2e} *_H(2\widehat F/\sqrt3),\qquad *_H db=\frac{2e}{G}b .
$$
The two assertions are consistent by Eq. (21). Let $F=2|b|^2$ denote a scalar, **not** the spacetime Maxwell field. The remaining equations in (1) are
$$
 \begin{split}
 G-1+\tfrac12 G\Delta_H G&=F,\\
 {\rm Ric}(g_H)-2G^{-1/2}{\rm Hess}_H\sqrt G
 &=G^{-2}\big[(1/2+2F)g_H-6b\otimes b\big].                           \tag{2}
 \end{split}
$$
Here $\Delta_H$ is divergence of gradient. For example $\widehat F_{ab}\widehat F^{ab}=3F/G^2$. The generator $\partial_v$ is hypersurface orthogonal and degenerate at $r=0$.

## 2. Explicit data

Choose $T>0$, $B\in\mathbb R$. Put
$$
 D=1+T,\quad S=\sqrt{B^2+1+T/2},\quad
 A=(S+D)/2,\quad C=(S-D)/2,\qquad
 k=2AC-B^2/2=-T(3+2T)/4.
$$
For $-1<x<1$ let
$$
 Q=1-x^2,\quad G=A+Bx+Cx^2,\quad
 Y=Q/G,\quad F=T+kY,\quad \dot f=G f'(x).
$$
Primes mean $x$ derivatives. Let $P=u+v_1 x+w x^2$ have two real components, with constant coefficient vectors chosen so that
$$
 u\wedge v_1=-e(TA+k),\qquad
 2u\wedge w=-e TB,\qquad v_1\wedge w=-e(TC-k),                           \tag{3}
$$
where $\wedge$ on vectors is the ordered two-by-two determinant. Any nonzero triple of such minors is realizable. For instance choose the two columns corresponding to a nonzero prescribed minor with that determinant, then solve the two remaining linear equations for the third column. All choices differ by a determinant-one basis change. Equivalently $P\wedge P'=-e(TG+kQ)$.

With local angles $\phi^1,\phi^2$ use $b=(P_i/G)d\phi^i$, differentiating its coefficients when writing $\dot b$. The horizon metric is
$$
 g_H=\frac{dx^2}{Y}+\gamma,\qquad
 \gamma=\frac2F\left(b\otimes b+\frac Y4\dot b\otimes\dot b\right).       \tag{4}
$$
For example $T=6,\ B=0,\ e=1$ gives $G=(9-5x^2)/2$, $k=-45/2$, and one can take $P=(1-5x^2/3,-(9/2)x)$ **with the minors fixed by (3)**. The general construction and the verification below do not require any numerical shooting.

The endpoint values $G_\pm=S\pm B$ are positive and
$G=G_+(1+x)^2/4+G_-(1-x)^2/4+DQ/2>0$.
Direct expansion gives
$$
 \dot Y^2=4-4DY-2kY^2,\qquad \ddot Y=-2(1+F),\qquad
 k\dot Y^2=T-4F-2F^2 .                                                \tag{5}
$$
The last identity uses the value of $k$ above. Since $F=T$ at both ends, it cannot reach zero by the last identity and $k<0$. Thus $F>0$ throughout.

## 3. Maxwell equation and regularity

Take $dx\wedge d\phi^1\wedge d\phi^2$ positive. By (3), $b\wedge\dot b=-eF$ as a determinant of rows of coefficients. Thus $\det\gamma=Y$, and the coordinate volume density of $g_H$ is one. The covectors $b,\dot b$ are perpendicular, with $|b|^2=F/2$. Therefore $*_H db$ is parallel to $b$ and $b\wedge db=(eF/G)\,{\rm vol}_H$ as differential forms. This gives the required Maxwell equation with its sign. Also
$$
 G\Delta_HG=G(YG')'=\dot{(Q'-\dot Y)}=-2G-\ddot Y .
$$
Hence the scalar equation in (2) follows.

At $x=\pm1$ the collapsing axis is the kernel of the row $b_\pm$. These axes are distinct since
$$
 P(-1)\wedge P(1)=-2e(TD+2k)=eT\ne0 .
$$
Choose a generator $V_\pm$ of each kernel so that
$|\dot b_\pm(V_\pm)|=\sqrt{2T}\,G_\pm$.
Declare both flows to have period $2\pi$ in the lattice they generate. Indeed, in proper distance $\rho$ from the corresponding endpoint, $1\mp x=\rho^2/(2G_\pm)+O(\rho^4)$ and $Y=\rho^2/G_\pm^2+O(\rho^4)$. All coefficients are analytic in $\rho^2$, the collapsing diagonal is $\rho^2+O(\rho^4)$, the mixed entry is $O(\rho^2)$, and $b(V_\pm)=O(\rho^2)$. These are smooth polar tensors, including the potential itself. Collapsing the two basis circles at opposite ends gives $S^3$. One can use any superlattice keeping both axis generators primitive, giving a free finite cyclic quotient, since the quotient injects into the remaining circle at either axis. Conversely these are exactly the period choices for which both ends are regular.

## 4. Orbit Einstein equations

Here is a calculation allowing $k=2AC-B^2/2$ initially independent of the final restriction. Keep $D=A-C=1+T$ and (3). Write $F=T+kY$. The first two identities in (5) remain valid. As a determinant one has
$$
 b'\wedge b''=\frac{2}{G^3}
 \left(C\,u\wedge v_1-B\,u\wedge w+A\,v_1\wedge w\right)=\frac{2ek}{G^3}.
$$
This follows either by quotient differentiation or by taking the determinant of the three columns $(P,G),(P',G'),(P'',G'')$ in homogeneous coordinates. Using $b\wedge\dot b=-eF$ gives
$$
 \ddot b=\frac{2k}{F}b+\frac{\dot F}F\dot b .
$$
Let $E$ be the matrix of rows $b,\dot b$ and $J=\dot E E^{-1}$. Put $t=kY/F$, $L=\dot Y$. From (4),
$$
 J=\begin{pmatrix}0&1\\ 2k/F&\dot F/F\end{pmatrix},\qquad
 M=E(Y\gamma^{-1}\dot\gamma)E^{-1}=
 \begin{pmatrix}
 -tL&Y(1+t/2)\\4+2t&(1+t)L
 \end{pmatrix}.                                                        \tag{6}
$$
The mixed-index Ricci tensor of the two orbit directions in the full metric is
$$
 -\frac1{2G}\partial_x(Q\gamma^{-1}\gamma')
     =-\frac1{2G^2} E^{-1}\big(\dot M+[M,J]\big) E .                     \tag{7}
$$
For example (7) follows from the proper-distance shape operator $\sqrt Y\,\gamma^{-1}\gamma'/2$, differentiating its product with the slice volume factor $G\sqrt Y$ and dividing by that factor with a minus sign. The intrinsic Ricci tensor of the torus block on the slice is zero.

By (2) the matrix in parentheses in (7) must equal $\mathrm{diag}(-1+2F,-1-4F)$, since $b^\sharp\otimes b$ has first eigenvalue $F/2$. From $\dot t=t(1-t)L/Y$ both off-diagonals vanish and the trace is $\ddot Y=-2(1+F)$. The first diagonal minus the required value is
$$
 2t(1+F)-\frac{kT L^2}{F^2}+t^2-4+1-2F
 =-\frac{T}{F^2}(4k+3T+2T^2).                                         \tag{8}
$$
This proves the orbit equations precisely for the displayed value of $k$ when $T>0$.

The mixed radial-orbit terms vanish by the block form and homogeneity of the slices. The remaining radial equation follows from the contracted Bianchi identity. Indeed the Maxwell stress tensor is conserved since the Chern–Simons term is metric independent and the Maxwell equation holds. If the trace-reversed Einstein equation in Ricci form has only a normal-normal residual $U$ in a unit radial frame, then the usual Einstein residual has normal eigenvalue $U/2$ and every tangential eigenvalue $-U/2$. Its divergence gives $(G^2Y U)'=0$. The verified smoothness of both ends forces this constant to vanish. This completes direct verification of the solutions.

## 5. Exhaustion in the two-rotation class

For a compact static dyonic solution with effective two-torus symmetry take orbit-volume coordinate $x$ in which $g_H=dx^2/Y+\gamma_{ij}d\phi^id\phi^j$, $Y=\det\gamma$. Cross terms can be removed on the open interval by shifting the angles. To see the interval normalization directly, trace the orbit Einstein equations as in (7), before specifying $Q=GY$. The canonical $b$ is angular since $db$ is closed invariant with torus-torus component constant and zero at an axis. Even in the absence of axes this component vanishes since $b$ is an invariant global primitive. Then $*_H db$ is angular. The trace yields
$$
 -(GY')'=2(1+F)/G,\qquad
 (YG')'=2(1+F)/G-2
$$
by the scalar equation. Hence $(GY)''=-2$, excluding a periodic orbit coordinate. With two regular axes an affine change of the coordinate and a compensating constant angular basis change put $GY=1-x^2$ on $[-1,1]$.

Now use the hidden symmetry result of [Kunduri and Lucietti (2011)](https://arxiv.org/pdf/1104.2260), (3.17), (4.18) and (4.24). For the compact interval case in minimal supergravity the warp factor is quadratic in this normalized orbit coordinate and each magnetic potential is a quadratic divided by the warp factor. Constant normalizations and shifts of these potentials preserve this form. Thus $G=A+Bx+Cx^2$, and our particular primitive has $b_i=P_i/G$ with quadratic numerators. No assumption that this potential is Killing is made.

The scalar equation and the first identity of (5) give $F=A-C-1+kY$, and Maxwell gives the determinant (3). In the interior $F>0$, since the first-order linear equation $*_H db=2eb/G$ for the two angular coefficients would force $b$ identically zero if both vanished at an interior point. At an end $T=F(\pm1)\ge0$. If $T=0$, smoothness implies both angular components vanish there. Thus $P\wedge P'$ has at least a double zero there, whereas $-ekQ$ has only a simple zero unless $k=0$. The latter would imply $F=0$ everywhere. Hence $T>0$. The Maxwell equation also fixes the inverse metric inner products of $b,\dot b$ to be $F/2,2F/Y$ with zero mixed product, proving (4). Equation (8) then forces $4k=-3T-2T^2$ and $G_+G_-=D^2+2k=1+T/2$. This recovers the stated parameters and axes, completing the classification in this branch. The unrestricted problem without the two rotations is left open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004323/)

Kunduri and Lucietti, [Static near-horizon geometries in five dimensions](https://arxiv.org/pdf/0907.0410), §3, Eqs. (19)–(22), and the projection issue in Lemma 1. Kunduri and Lucietti, [Constructing near-horizon geometries in supergravities with hidden symmetry](https://arxiv.org/pdf/1104.2260), Eqs. (3.17), (4.18), (4.24), for the functional form in the two-rotation sector. See also [Existence and uniqueness of near-horizon geometries for 5-dimensional black holes](https://arxiv.org/abs/1812.08285) for the harmonic-map setting.
