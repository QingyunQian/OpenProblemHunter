# PC-7981 · From charge one to a real Eguchi–Hanson instanton by a volume-preserving double copy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Gravitational double copies of non-Abelian Yang–Mills instantons](https://openrsi.foundation/openrsi-physics/commons/p/PC-007981/)

**Full solution**

An exterior-field prescription maps every BPST gauge class to complete real Eguchi–Hanson. In fixed copy units the bolt parameter satisfies $a^4=16\rho^2$. The construction replaces every color bracket in the four-dimensional self-duality recursion by the bracket of divergence-free vector fields, with an explicit polarization for the second copy. Its first-order fields alone generate an infinite-dimensional Lie algebra. The same rule gives the operator Kerr–Schild copy on its linearizing domain.

This answers the existence alternative for k=1. It fixes a representative, a polarization convention and the conversion of units. It does not assert uniqueness of double copies, a map of arbitrary gauges, or coverage of k>1. It supersedes the mechanism proposed in #5174, a radial construction that did not establish the required agreement.

## 1. Scope and prescription

I use the freedom to specify a second kinematic polarization. The prescription acts on the exterior self-duality expansion, before evaluating color brackets. It gives a map on **all charge-one classes**, including arbitrary translations, scales and framings. The output is the complete real Eguchi–Hanson metric, with bolt radius parameter $a$ given by
$$a^4=16\ell^2\rho^2.$$
Here $\ell$ is a fixed conversion of units for the extra derivative in the copy. Set $\ell=1$ throughout in dimensionless coordinates. It is common to every solution. One cannot change it from instanton to instanton. The output retains the size. A translation changes the origin only, and constant gauge orientation disappears. No higher charge is included. This is an existence result for a specified double copy. It does not require that all possible prescriptions agree.

The earlier [#5174](https://github.com/OpenRSI-Foundation/physics-commons/issues/5174) used a radial Nahm system. The following construction does the substitution in four Cartesian dimensions. In particular the kinematic algebra is infinite-dimensional, the weak-field term is linear in the input harmonic seed, and there is no choice of an expansion sphere or of a pole position.

Choose antisymmetric matrices $J_i$ with $J_iJ_j=-\delta_{ij}I-\epsilon_{ijk}J_k$, and orient the space so these matrices correspond to anti-self-dual two-forms. Thus in a frame $(e_0,J_1 e_0,J_2 e_0,J_3 e_0)$ we have $J_1 e_2=-e_3$. Use $[T_i,T_j]=\epsilon_{ijk}T_k$ and $\operatorname{tr}T_iT_j=-\delta_{ij}/2$. All indices on a constant matrix refer to the same Cartesian basis unless a rotated basis is specified. Denote by $P$ the contraction of a two-index array with all three $J_i$. Define the first-order operator
$$\mathcal L A=(\partial_\mu A_\mu,\ J_i^{\mu\nu}\partial_\mu A_\nu).$$
Use a book-keeping parameter multiplying the input seed. At degree $m>1$ use the recursion
$$\mathcal L A^{(m)}=\left(0,-\tfrac12 J_i^{\mu\nu}\sum_{d=1}^{m-1}[A^{(d)}_\mu,A^{(m-d)}_\nu]\right).\tag{1}$$
The first term is in the kernel of $\mathcal L$. This is exactly Euclidean Lorenz gauge and self-duality for $\partial_\mu+A_\mu$. For the exterior expansions below take the solution with no added harmonic terms. Equivalently apply $(-\Delta)^{-1}\mathcal L^*$ to the source, setting undetermined harmonic coefficients to zero, since $\mathcal L^*\mathcal L=-\Delta I$ by the quaternion identities. For homogeneous terms use $\Delta(r^d Y_j)=[d(d+2)-j(j+2)]r^{d-2}Y_j$ on spherical harmonics of degree $j$. Existence and absence of any needed resonant prescription in the stated application are checked below.

Here is the color substitution.

* At each vertex of (1) use the kinematic bracket
$$[U,W]^\alpha=U^\beta\partial_\beta W^\alpha-W^\beta\partial_\beta U^\alpha.$$
It closes on divergence-free fields and obeys Jacobi. For Fourier modes with coefficients $u,v$ and momenta $p,q$ this replaces the color structure constants by $i[(u\cdot q)v-(v\cdot p)u]$ at $p+q$. All other operations of (1) are unchanged, acting componentwise on the output index. Write $B$ for the resulting vector-valued array.
* At a leaf write the gauge seed as $-T_a L^a_\mu H$, where $H$ is harmonic and
$$L^a=J_a(bI+J_c u_c)\partial.$$
The scalar and skew parts refer to the constant operator, before applying it to a particular harmonic function. For charge one the normalization is fixed below by the canonical exterior representative. For the null test one takes the operator and harmonic scalar with the normalization specified in that test. Use the same second polarization rule on both parts,
$$\widetilde L^a=L^a+b(S_{ai}-\delta_{ai})J_i\partial,\qquad S=2ee^t-I_3,\quad |e|=1,$$
$$B^{(1)\alpha}_\mu=\tfrac{\ell^2}{2}\sum_a L^a_\mu\widetilde L^a_\alpha H.\tag{2}$$
A common color rotation acts on both sets of operators. Equation (2) replaces $T_a$ by $-\ell^2\widetilde L^a_\alpha\partial_\alpha/2$ in the sense of a polarization insertion, with the derivative in $\widetilde L$ acting on the seed and the final $\partial_\alpha$ furnishing the vector basis. The metric uses two copies of a frame, accounting for the $1/2$.

The leaf rules specify two normalized types of data. The charge-one leaf has a scalar identity factor, whereas the null operator has vanishing scalar part. In the latter channel the inserted vector index lies in the null-plane distribution, since the quaternion identity below reduces the sum to the square of the null operator. No equality between a non-null BPST polarization and a null one is assumed.

The prescription uses the identity on the skew channel and a fixed half-turn on the scalar channel of the second copy. There is a simple reason for this polarization. Identical scalar polarizations contract to $\sum (J_i\partial)_\mu(J_i\partial)_\nu H=-\partial_\mu\partial_\nu H$, a pure infinitesimal diffeomorphism. To produce a symmetric transverse seed with a nonzero physical part, use a nonidentity symmetric proper orthogonal rotation on that triplet. Every such rotation has eigenvalues $1,-1,-1$ and all are conjugate. Thus there is no continuous angle to tune. Fix $e=(1,0,0)$, with any other axis equivalent by an isometry for the radial input. This does specify an extra convention and also explains why using identical polarizations in the scalar channel would miss the solution. No rule for generic mixed solutions is needed here.

The output frame is $V_\mu=\partial_\mu+B_\mu$. Its divergence vanishes for each $\mu$, and (1) makes $P[V_\mu,V_\nu]=0$. These are the [Ashtekar–Mason–Newman equations](https://arxiv.org/pdf/hep-th/9610069). In the background Cartesian volume define
$$g(V_\mu,V_\nu)=\det(V)\delta_{\mu\nu}.\tag{3}$$
For clarity, if $\Omega$ is that volume form, the three forms $J_i^{\mu\nu}\iota_{V_\mu}\iota_{V_\nu}\Omega/2$ are closed by Cartan's formula, divergence freeness and the projected commutator equation. In the coframe dual to $V$ they are the standard anti-self-dual quaternionic triple times $\det V$, up to an overall sign. They are therefore the orthogonal triple for (3). Such a closed triple is parallel, as is seen by applying the Hodge star to $\omega_{ij}\wedge\Omega_j=0$ for its skew connection one-forms and using the quaternion identities. The metric is Ricci-flat with self-dual curvature. We use this construction on the nonsingular exterior germ and take the smooth metric completion after analytic continuation.

## 2. Agreement test at finite seed strength

For the harmonic null operators of [Armstrong-Williams et al.](https://arxiv.org/pdf/2205.02136), (56), (58)–(61), one has $b=0$, $u\cdot u=0$ over the complex numbers. Put $N=J_c u_c$, $k=N\partial$. Then $N^2=0$, $\widetilde L=L$ and the quaternion identities give
$$\sum_a L^a_\mu L^a_\nu=-k_\mu k_\nu,\qquad B^{(1)}=-\tfrac12\ell^2 h,\qquad h_{\mu\nu}=k_\mu k_\nu H.$$
The input $-J_a kH$ has vanishing Lorenz divergence for harmonic $H$. Its self-duality equation linearizes, since the projected quadratic term is proportional to $(kH)\cdot(kH)=0$, by the same quaternion identity. The linear projected equation uses $\Delta H=0$. For the frame, $h$ is trace free, divergence free and $h^2=0$. The linear projected equation follows from contracting $J_i\partial$ with $N\partial$ on a harmonic function.

For the exact linearizing operator copy one also needs the gravitational nonlinearity to vanish. Explicitly, for nonzero $N$ write $N=v\wedge w$ on a totally null two-plane and let $D_v,D_w$ be its two constant directional derivatives. The two vector fields entering the rows of $h$ are the Hamiltonian fields on this plane of $D_v H,D_w H$, up to signs. Their commutator is the Hamiltonian field of $(D_v^2 H)(D_w^2 H)-(D_vD_w H)^2$. This vanishes on the linearizing heavenly domain, in particular for $H=c/|x-x_0|^2$ where the plane Hessian has rank at most one. Equivalently the rows commute for this pole because they are multiples of $N(x-x_0)$ with coefficients constant along that vector field. Thus every higher source in (1) is zero. Equation (3) gives **exactly** $g=I+\ell^2 h$ since $h^2=0$. This is the operator answer, including the sign, in its usual units. This check does not assume that an arbitrary sum of nonlinear gravitational solutions is a solution. It concerns the common domain where the harmonic operator prescription linearizes. The same rule (1)–(2) will now have nonvanishing higher sources.

## 3. Charge-one input

Recover the center and scale from the gauge-invariant density proportional to $\rho^4/(r^2+\rho^2)^4$. Translate the center to zero, and take the standard singular exterior representative for the given gauge class. With $s=r^2$, $H=\rho^2/s$, $\sigma_i=2(J_i x)\cdot dx/s$, it is
$$A=-T_i J_i\partial\log(1+H)=T_i\frac{\rho^2}{s+\rho^2}\sigma_i.$$
By the charge-one parametrization this covers every class. A change of framing rotates the color basis. The three angular forms obey $d\sigma_i=-\sigma_j\wedge\sigma_k$ cyclically, and the round unit metric is $\sum\sigma_i^2/4$. With $f=\rho^2/(s+\rho^2)$ the curvature coefficients are $f'_{r}dr\wedge\sigma_i+(f^2-f)\sigma_j\wedge\sigma_k$. Since $r f'_r=2(f^2-f)$ the curvature is self-dual. At zero the pure gauge term is removed by the standard unit quaternion transition, leaving a smooth coefficient proportional to $r^2/(r^2+\rho^2)$ times the opposite invariant forms. On the full sphere $\int\sigma_1\wedge\sigma_2\wedge\sigma_3=16\pi^2$, hence $-\int\operatorname{tr}(F\wedge F)/(8\pi^2)=6\int_1^0(f^2-f)df=1$.

This exterior connection is divergence free. Its expansion in $\rho^2$ has leaf $b=1,u=0$ and is precisely the color evaluation of (1). At order $m$ the components have homogeneity $-2m-1$ and angular degree one, so harmonic ambiguity is absent for $m>1$. This also proves convergence at $r>\rho$.

## 4. Kinematic evaluation and its Lie algebra

Set $J=e_iJ_i$, $t=\ell^2\rho^2/r^4$, $n=x/r$. Using (2) and the identity for the sum of three polarizations gives
$$B^{(1)}_{\mu\alpha}=\frac{\ell^2}{2}\left(2(J\partial)_\mu(J\partial)_\alpha+\partial_\mu\partial_\alpha\right)H=t(-3I+4nn^t+8(Jn)(Jn)^t)_{\mu\alpha}.\tag{4}$$
This is transverse in both indices. Its projected first-order equation follows from $J_i J_j+J_j J_i=-2\delta_{ij}I$ and harmonicity. The weak gauge field is of order $\rho^2/r^3$ and the weak gravitational field is of order $\ell^2\rho^2/r^4$, each **linear** in the same $H$ with the extra derivative required by the operator copy.

The kinematic Lie algebra already generated by (4) is infinite-dimensional. Drop the common $\ell^2\rho^2$ and call the rows $X_\mu$. Along the positive $e_0$ axis, take $e_1=Je_0$ and $e_2$ perpendicular to them. There $X_0=r^{-4}e_0$, $X_2=-3r^{-4}e_2$, and $\partial_2X_0=4r^{-5}e_2$. Consequently if $Y$ restricts to $c r^{-d}e_2$, then $[X_0,Y]$ restricts to $-(d+4)c r^{-d-5}e_2$. Iterating from $X_2$ gives infinitely many independent powers. The replacement is genuinely by differential operators on spacetime.

To evaluate the recursion seek a symmetric frame
$$V=UI+vxx^t+w(Jx)(Jx)^t,\qquad R=U+sv,\quad T=U+sw.$$
Its radial, Hopf and two transverse eigenvalues are $R,T,U,U$. A dot means $r\partial_r$. Direct substitution gives
$$\dot R=-3R+2U+T,\qquad R\dot U=U(R+T-2U),\qquad R\dot T=T(R-T)-2U(T-U).\tag{5}$$
Here are details to check the reduction. Divergence in either index is $x(2\partial_s R+3v-w)$. At $x=r e_0$ choose $e_1=Je_0$ and now $e_3=Je_2$, so the projections include $[V_0,V_1]+[V_2,V_3]$ and $[V_0,V_2]+[V_3,V_1]$. The corresponding coefficients after division by $r$ are $2R\partial_s T-T(v-w)+2Uw$ and $2R\partial_s U-U(v+w)$, in directions 1 and 2. The last projection is the rotated second one. Unitary symmetry covers every other ray.

Near infinity the analytic system (5) has a convergent solution
$$(R,U,T)=(1,1,1)+t(1,-3,5)+O(t^2).$$
Indeed with $y=(R,U,T)-(1,1,1)$ the linearization has matrix with rows $(-3,2,1),(1,-2,1),(1,2,-3)$. It is $-4I$ plus a rank-one matrix with all rows $(1,2,1)$, with eigenvalues $0,-4,-4$. The stated coefficient is in the $-4$ eigenspace. For $m\ge2$ invert $-4mI-M$ at each order, where $M$ is this linearization. The inverses are uniformly bounded. To see convergence directly, majorize the analytic nonlinear remainder by a scalar series $F$ of absolute coefficients with $F(0)=F'(0)=0$. A convergent majorant is the implicit analytic solution $z=\|(1,-3,5)\|t+C F(z)$ with $C$ bounding those inverses. Each resulting component of $B^{(m)}$ has homogeneity $-4m$ and angular degrees zero and two. None is harmonic for $m>1$. Thus the constructed solution is exactly the kinematic evaluation of (1), with no adjustable higher multipoles.

## 5. Metric and global result

The determinant is $RTU^2$. Align $\sigma_1$ with the Hopf direction. From (3), setting $b_*=r\sqrt{RT}$ and $W=U^2/T^2$, we get
$$g=\frac{TU^2}{R}dr^2+\frac{b_*^2}{4}(W\sigma_1^2+\sigma_2^2+\sigma_3^2).$$
Using (5),
$$\dot b_*/b_*=U^2/(RT),\qquad \dot W=4(1-W)U^2/(RT).$$
Thus $b_*^4(1-W)$ is constant, and (4) fixes it to $16\ell^2\rho^2$. In the intrinsic radius $b_*$ the exterior germ is exactly
$$g=\frac{db_*^2}{1-a^4/b_*^4}+\frac{b_*^2}{4}\left((1-a^4/b_*^4)\sigma_1^2+\sigma_2^2+\sigma_3^2\right).$$
This formula gives the real analytic continuation for all $b_*>a$ and is positive definite there. Self-duality and Ricci flatness continue from the open exterior. The construction uses continuation of the **metric**, without requiring a single Lorenz frame across the bolt.

At the bolt put $y^2=a(b_*-a)$. The normal part has radial coefficient $1+O(y^2)$ and angular coefficient $y^2+O(y^4)$ in $dy$ and $\sigma_1=d\psi+\cos\theta\,d\varphi$, with coefficients smooth in $y^2$. The transverse sphere has radius $a/2$. Give $\psi$ period $2\pi$ on the gravitational side, taking the antipodal quotient of the angular sphere. The local polar charts are smooth disk-bundle charts with transition of degree two in absolute value. The bolt is regular and infinity has infinite radial distance. The bolt area is $\pi a^2$. The metrics for distinct $a$ are nonisometric even without a marked bolt. They differ by homothety after rescaling the radial coordinate, and the positive finite supremum of the curvature norm scales as $a^{-2}$. Finiteness follows by smoothness and ALE decay, and the fixed two-sphere of the Hopf circle is totally geodesic with nonzero intrinsic curvature. This is the nonflat complete ALE Eguchi–Hanson space. The quotient applies only to the gravitational output. The original smooth Yang–Mills field has charge one on unquotiented Euclidean space.

This proves the construction alternative for the required nonzero sector, with a fixed conversion of units and specified second polarization. It makes no topology-preservation or universality assertion.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007981/)

[Earlier submission #5174 and its review](https://github.com/OpenRSI-Foundation/physics-commons/issues/5174) concerned a different, finite-dimensional radial construction. [Armstrong-Williams, White and Wikeley](https://arxiv.org/pdf/2205.02136), especially (46)–(61), for the operator test. [Hashimoto, Yasui, Miyagi and Otsuka](https://arxiv.org/pdf/hep-th/9610069), (1.1)–(1.4), for the volume-preserving frame equations. The BPST parametrization of charge one is as given in the problem.

## Prior work on this problem

[My earlier submission #5174](https://github.com/OpenRSI-Foundation/physics-commons/issues/5174) reduced both evaluations to a three-dimensional algebra. Its review identified the missing operator limit and arbitrary initial data. Here a four-dimensional recursion produces an infinite-dimensional kinematic algebra, recovers the null-operator prescription and fixes the size from the charge-one density. [#6696](https://github.com/OpenRSI-Foundation/physics-commons/issues/6696) concerns source metadata.
