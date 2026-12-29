# An order-by-order convolutional field map in BRST-adapted coordinates

## 1. Scope of the construction

This answer uses a nonlocal gauge and a Green operator on both sides. The map acts **on fields supplied to it**, including off-shell inputs. It intertwines the BRST differentials off shell and sends solutions to solutions. It uses no BCJ representation. There is a cost: its kernels include the interactions of the target theory. It is a field map, without a claim of computing gravity amplitudes purely by squaring Yang–Mills amplitudes.

Use the usual classical perturbiner domain in Minkowski dimension $D>2$. Take any finite list of distinct common seed frequencies $k_i$. Require distinct nonempty subset sums $p_I$, a fixed axial vector $n$ with $n\cdot p_I\ne0$, and $p_I^2\ne0$ for $|I|\ge2$. Singletons may be null. Arbitrarily many distinct nonparallel future null directions with generic energies work. On the left allow all coefficients of
$$\sum_{\emptyset\ne I} f_I\,a_I e^{ip_I x},\qquad a_I=\prod_{i\in I}a_i,$$
where commuting parameters obey $a_i^2=0$. Use independent parameters $\tilde a_i$ on the right and $a_i\tilde a_i$ on the target. Coefficients can carry additional Grassmann variables. Local products are ordinary products. This square-free convention extracts arbitrary multilinear orders with distinct external legs. The formulas are rational coefficient identities away from the listed poles, valid for complexified fields. No fixed upper order or fixed number of waves is used. This construction does not address resonant products, zero modes or a global nonperturbative gauge slice.

**Convolution.** On periodic waves use one spacetime period cell and ordinary position-space convolution. Take equal-dimensional colour spaces with a fixed invertible pairing $K$. The biadjoint spectator on the cell of volume $V$ is $V K^{-1}\delta$ with inverse $K\delta/V$, and is BRST inert. Thus
$$ f\circ g=f*\Phi^{-1}*g=V^{-1}\int_{\rm cell} f(y)^a K_{aa'}g(x-y)^{a'}\,dy.$$
For nonperiodic finite sums use the same volume-regularized prescription on expanding boxes, or normalized smooth dilates of a test window. Direct integration on each character gives
$$ (f\circ g)_I=f_I^a K_{aa'}g_I^{a'} $$
in the target parameter algebra. Equivalently apply ordinary whole-space convolution to the windowed first field, inverse spectator and second field before taking the limit. No square of a shell delta occurs. In particular derivatives may be put on either input with **no** Leibniz sum. The spectator fixes the identification of colour frames and can be transformed contragrediently under constant changes of basis. It is external, with no independent biadjoint field equation imposed. All Green and axial inverses below are translation-invariant convolutions on the same modes. Only the double-copy pairing uses the volume factor.

## 2. Free convolution including the nonminimal sector

Use $q A=\partial c$, $qc=0$, $q\bar c=b$, $qb=0$ and a second copy with the graded tensor differential. Put
$$
 u=\frac{n\cdot A}{n\cdot\partial},\quad C=A-\partial u,\quad
 T=C\cdot\circ\tilde C-q(\bar c\circ\tilde u+u\circ\bar{\tilde c}).
$$
Contraction in $C\cdot\circ\tilde C$ means $C^\mu\circ\tilde C_\mu$. Then $qT=0$ since $qu=c$. Let $M_{\mu\nu}=A_\mu\circ\tilde A_\nu$. Define a free map $D_0$ by
$$
 h=M+M^t-\frac{2\eta}{D-2}T,\qquad B=M-M^t,\qquad
 \phi=\sqrt{\frac{2}{D-2}}T ,
$$
$$
 c_h=c\circ\tilde A+A\circ\tilde c,\quad
 \lambda=c\circ\tilde A-A\circ\tilde c,\quad
 \rho=-2c\circ\tilde c.
$$
Use the same sum and difference replacing just the ghosts by antighosts for $\bar c_h,\bar\lambda$. Also put
$$
 r=\bar c\circ\tilde c+c\circ\bar{\tilde c},\qquad
 \bar\rho=\bar c\circ\bar{\tilde c}.
$$
Take the auxiliary images $b_h,b_B,\chi,\bar\chi$ to be the $q$-variations of $\bar c_h,\bar\lambda,r,\bar\rho$ respectively. This specifies every component. Direct differentiation gives
$$qh=2\partial_{(\mu}c_{h,\nu)},\quad qB=d\lambda,\quad
 q\lambda=d\rho,\quad qc_h=q\rho=q\phi=0.$$
In particular the ghost-for-ghost sign follows from $q(c\circ\tilde A)=-c\circ\partial\tilde c$.

Choose Feynman gauges with the gauge fermions
$$
 \Psi_Y=\int\bar c(\partial\cdot A+b/2),
$$
$$
 \Psi_G=\int\left[
 \bar c_h\cdot(G_h+b_h/2)+
 \bar\lambda\cdot(\operatorname{div}B+\partial r+b_B/2)
 +\bar\rho(\partial\cdot\lambda-\chi)\right],\qquad
 G_h=\operatorname{div}h-\tfrac12\partial\,{\rm tr}\,h .
$$
Use the added term $q\Psi$, where divergence contracts the first index. Here and below variational derivatives are taken in the full local field algebra before evaluating on waves, never by varying an action already restricted to positive frequencies.

The free actions are the usual Yang–Mills and Einstein-frame kinetic terms. With unit Einstein–Hilbert coefficient the graviton quadratic term is $-\tfrac14(\partial h_{\mu\nu})^2+\tfrac18(\partial\,{\rm tr}\,h)^2+\tfrac12G_h^2$ up to divergences. For the two-form use $-(dB)^2/12$. The ghost part for the two-form after integration by parts includes
$$
 -\bar\lambda\cdot\Box\lambda
 -(\partial\cdot\bar\lambda)(\partial\cdot\lambda)
 +(\partial\cdot\bar\lambda)\chi+\bar\chi(\partial\cdot\lambda-\chi)
 +\bar\rho\Box\rho .
$$
Eliminating the auxiliary pairs gives wave equations for all remaining fields, with the invertible trace reversal in the metric equation. In particular $\chi=\partial\cdot\lambda,\ \bar\chi=\partial\cdot\bar\lambda$.

On free input solutions $b=-\partial\cdot A$ and $\Box u=0$. Expanding $T$ now gives the familiar Feynman representative
$$T=A\cdot\circ\tilde A+\bar c\circ\tilde c-c\circ\bar{\tilde c}.$$
The exact correction in its off-shell lift is why the auxiliary equations and nilpotent BRST can both be kept. Indeed
$$
 b_h=-G_h,\quad b_B=-\operatorname{div}B-\partial r,\quad
 \chi=\partial\cdot\lambda,\quad\bar\chi=\partial\cdot\bar\lambda
$$
on these inputs, by direct substitution. For example the ghost contribution in $b_h$ is $-\partial(\bar c\circ\tilde c-c\circ\bar{\tilde c})$, just the trace-reversal correction. All remaining waves solve the free equations by the convolution derivative rule. The free map is thus an off-shell chain map and an on-shell solution map.

## 3. Nonlinear field coordinates with a linear BRST differential

In the following step all unprimed letters in §2 serve as **chart** fields. Call the map to conventional variables $R$. Its differential at the origin is identity. Gauge fix by the displayed gauge fermions **in these coordinates**, equivalently by their pullbacks through $R^{-1}$ on conventional variables. This is an explicit nonlocal nonlinear continuation of the free Feynman gauges.

On each Yang–Mills side use
$$
 U=e^{g u},\qquad \mathcal A=U^{-1} C U+g^{-1} U^{-1}dU,
 \qquad \mathfrak c=g^{-1}U^{-1}qU .
$$
These are formal power series regular at $g=0$. Hence $q\mathcal A=D_{\mathcal A}\mathfrak c$ and $q\mathfrak c=-g\mathfrak c^2$. The invariant action is Yang–Mills evaluated at $C$, since the transformation is a gauge transformation. This chart is inverse-recursive by increasing degree since its linear part is the identity. For example $\mathcal A=A+g([C,u]+[du,u]/2)+\cdots$.

On the gravity side let $N=n\cdot\partial$ and set
$$
 \xi_\nu=\frac{n^\mu h_{\mu\nu}}N-
 \frac{\partial_\nu n^\alpha n^\beta h_{\alpha\beta}}{2N^2},\quad
 L_\nu=\frac{n^\mu B_{\mu\nu}}N,\quad w=\frac{n\cdot\lambda}N,
 \qquad
 Q_h=h-\mathcal L_\xi\eta,\quad Q_B=B-dL .
$$
The derivative in the second numerator acts on the full contraction with constant $n$. Then $q\xi=c_h,\ qL=\lambda-dw,\ qw=\rho$ and $Q_h,Q_B,\phi$ are invariant. Use the formal map $F(x)=x+\xi(x)$. Define
$$
 \mathfrak g=F^*(\eta+Q_h),\quad
 \mathcal B=F^*Q_B+dL,\quad \varphi=F^*\phi,
$$
$$
 X=(dF)^{-1}qF,\quad
 \ell=qL-\mathcal L_X L+dw,\qquad
 \sigma=qw-\mathcal L_X w .
$$
Here $\ell,\sigma$ are the dressed two-form ghost and ghost-for-ghost. Keep the nonminimal doublets unchanged. In this convention $qF^*=\mathcal L_X F^*$ on invariant tensors and $qX=\tfrac12[X,X]$. It follows that $q\mathfrak g=\mathcal L_X\mathfrak g$, $q\varphi=\mathcal L_X\varphi$ and
$$
 q\mathcal B=\mathcal L_X\mathcal B+d\ell,\quad
 q\ell=\mathcal L_X\ell+d\sigma,\quad q\sigma=\mathcal L_X\sigma.
$$
Indeed $(q-\mathcal L_X)^2=0$ and it commutes with the spacetime differential in the component-wise ghost convention. The map again begins with identity on every component. There is no quotienting away of pure gauges in the chain-map assertion.

Use the action
$$
 \int\sqrt{-\mathfrak g}\left[
 R(\mathfrak g)-\tfrac12(\partial\varphi)^2
 -\tfrac1{12}e^{-\sqrt{8/(D-2)}\,\varphi}(d\mathcal B)^2\right]
$$
with contractions by $\mathfrak g$. In chart variables this is the same invariant action on $(\eta+Q_h,Q_B,\phi)$ modulo a boundary term. This is the full two-derivative massless theory, including its scalar and two-form interactions. The formal pullbacks need only Taylor expansion through the current order.

## 4. Recursion and proof

For either theory, denote all chart components by $z$, physical bosonic fields by $a$, and their invariant projections by $\Pi a$ (including the dilaton unchanged). The difference of the exact invariant action at $\Pi a$ and its quadratic part is $V(\Pi a)$ of degree at least three. Its Euler derivative
$$
 \mathcal N(a)=\Pi^* V'(\Pi a)
$$
is computed with the *formal adjoint* in the chosen variational pairing. For inverse derivatives the adjoint multiplier is evaluated at $-p$. The ungauge-fixed quadratic part at $\Pi a$ equals that at $a$ by linear gauge invariance. Thus the complete chart equations are the free gauge-fixed equations plus $\mathcal N$ in the physical rows only. No ghost interaction was dropped: the nonlinear coordinates and gauge fermion made the ghost system free at the classical level.

Two exact identities are essential. First $q\mathcal N=0$ since $q\Pi a=0$. Second $\mathcal N$ is transverse in each gauge field by $\Pi D_{\rm lin}=0$, with $D_{\rm lin}$ the linear generator. For the symmetric tensor this means zero divergence of the source itself. For the two-form it means zero first-index divergence.

Let $K_0$ be the constant free boson equation operator after eliminating auxiliaries. Define $G$ by its ordinary Fourier inverse at each composite frequency and zero on singleton coefficients. For example with the displayed Einstein normalization the metric inverse solves
$\tfrac12\Box(\delta h-\eta\,{\rm tr}(\delta h)/2)=\mathcal N_h$.
Thus $G\mathcal N$ has zero de Donder functional for the metric and zero divergence for the gauge vector and two-form, by transversality. The scalar inverse is the usual wave inverse. The $r$ auxiliary gauge-fixing scalar needs no shift. Define
$$
 \mathcal M(z)_a=a+G\mathcal N(a),\qquad
 \mathcal M(z)_{\rm other}=z_{\rm other}.
$$
Since $\mathcal N$ has no singletons, $K_0 G\mathcal N=\mathcal N$. The vanishing gauge functionals mean that the auxiliary field equations remain unchanged by this shift, also **before** eliminating the auxiliaries. The free physical equation evaluated on the shifted fields gains exactly the indicated interaction derivative. Hence
$$
 E_{\rm free}(\mathcal M z)=E_{\rm chart}(z).
$$
This argument also works for the ungauge-fixed classical equations directly, since the difference in kinetic operators vanishes on shifts with zero gauge functional. Further $\mathcal M$ intertwines $q$: the shift is invariant and the linear physical variation involves only unshifted ghosts. Invert $\mathcal M$ by $a=y_a-G\mathcal N(a)$, increasing subset cardinality. In particular the composite coefficient at order two subtracts $G\Pi^*V_3'(\Pi y_a)$, where $V_3$ is the cubic part. All higher coefficients depend only on already computed lower coefficients.

The requested dictionary on conventional configurations $Z,\tilde Z$ is
$$
 \boxed{\quad
 R_G\mathcal M_G^{-1}
 D_0\big(\mathcal M_Y R_Y^{-1}Z,\
        \mathcal M_{\tilde Y} R_{\tilde Y}^{-1}\tilde Z\big).
 \quad} \tag{3}
$$
This gives an algorithm of additions, derivatives, pointwise products, the stated convolutions and finite power-series inversions in each degree. In particular it specifies its own interaction kernels directly by functional differentiation of the displayed actions and $-\tfrac14 F^a_{\mu\nu}F_a^{\mu\nu}$ on the Yang–Mills sides. It does not ask for a nonlinear boundary-value problem to be solved as an oracle. Every factor is an off-shell chain map by the preceding checks. For solution inputs, invertible changes of field coordinates preserve the variational equations by the chain rule. The two $\mathcal M$ factors give free solutions, §2 supplies a free solution, and the inverse gravity map then gives a full interacting solution. The leading bilinear term is exactly §2, since all other factors are tangent to identity.

For ordinary source-free classical solutions before gauge fixing, set the nonminimal and ghost variables to zero. The same recursion maps their equations to the free gauge-invariant equations. At a non-null free frequency a solution is pure gauge, hence $C=0$ on either Yang–Mills side. At null momenta free Maxwell solutions obey $\partial\cdot A=0$. The single-copy product then has transverse two-form, de Donder metric and free scalar. At non-null momenta the pure gradients yield only a pure metric gauge and zero scalar and two-form. This verifies the ordinary gauge-invariant solution assertion separately. Nonzero ghosts belong to the gauge-fixed system and the off-shell BRST statement.

The on-shell map has the familiar freedom of a wave-operator construction: the chosen free data specify the incoming matched polarizations. This does not promise that one process computes the other theory's S-matrix without further work. The axial inverses and the spectator normalization fix nonlocal choices, and the singular resonant or nonperturbative cases are outside this order-by-order result.

## 5. A two-wave test with a nonzero nonlinear output

Use $D=4$, signature $(-+++)$ and momenta $k=(1,1,0,0)$ and $l=(1,0,1,0)$. Take unit spatial polarizations $e_y,e_z$ respectively in both copies. Choose orthonormal colours $T_1,T_2$ with $[T_1,T_2]\ne0$ in each copy, and identify the colour frames with $K=I$. Complete the Maxwell seeds to Yang–Mills solutions by the recursion. In the usual expansion of $D^\mu F_{\mu\nu}$ the bilinear commutator current is $2ig[T_1,T_2]e_{z,\nu}$ on the sum character, since $l\cdot e_y=1$ and the reverse contraction and inner polarization product vanish. Both factors are genuine non-Abelian configurations.

On the matched singleton legs the target has zero two-form, unit scalar amplitudes, and metric polarizations $2 e_y e_y-\eta$ and $2 e_z e_z-\eta$. They satisfy linear de Donder gauge. Thus the sum-mode scalar equation in conventional variables is
$$
 -(k+l)^2\varphi_{12}
 + (2 e_y e_y-\eta)^{\mu\nu}l_\mu l_\nu
 + (2 e_z e_z-\eta)^{\mu\nu}k_\mu k_\nu=0 .
$$
There is no first-order background scalar gradient or three-form. The determinant and inverse-metric derivative terms cancel by linear de Donder. Hence $2\varphi_{12}+2=0$ and $\varphi_{12}=-1$. In (3) the two free input images can be taken to have only singleton waves, so this mixed coefficient has to be generated by the nonlinear completion. It cannot be obtained by pairing only the free fields. This provides a direct hand check of a nonzero interaction, in addition to the separate finite BRST and mode checks.
