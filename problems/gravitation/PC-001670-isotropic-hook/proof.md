# A rank-two isotropic bar-hook for contorted two-spheres

## The class and the extra choice made by this prescription

Retain the original kinematical twistor $A$, with $A(Z,W)=iA_S[\omega,\lambda]$ in Godazgar–Kaderli conventions. The following **charge-dependent** natural operation uses the surface Sen geometry including the curvature integral defining $A$. It does not postulate a universal infinity twistor independent of that geometry. It makes the bar-hook product real without dropping rank or changing $A$.

Write $T$ for the four-dimensional complex kernel and $E_p:T\to{\mathbb T}_p$ for evaluation of $(\omega^A,\pi_{A'})$ with $\pi=i\Delta\omega$ in local-twistor conventions. Require each $E_p$ to be invertible, and a spacelike nonzero mean curvature vector. The unique future unit normal perpendicular to it defines positive spinor norms. Give $T$ the positive metric $G$ obtained by averaging $|\omega|^2+R^2|\pi|^2$ with these norms, $R$ the area radius. Use normalized area averages throughout. Two other natural objects are
$$
 C=\left\langle E_p^{-1}b_p\overline{E_p}\right\rangle,\qquad
 h=\left\langle E_p^* h_p\right\rangle.
$$
Here $h_p$ is the standard local Hermitian pairing, $b_p$ the ordinary local flat hook $(\bar\omega,\bar\pi)\mapsto(\epsilon^{AB}\bar\pi_B,0)$. The star on the metric means pullback. Fix signs for the usual $P=-AB$ convention. Flat translations preserve both local tensors, so for restrictions of global Minkowski twistors $C=B_{\rm flat}$ and $h=h_{\rm flat}$.

**Open tests on a surface.** Require a singular-value gap after the second singular value of $C$ in $G$, and write $L_0$ for its leading left two-plane. Require $A$ invertible. On the compact set of $A$-isotropic two-planes choose the **unique** minimizer $L$ of
$$\|P_L-P_{L_0}\|_{\rm HS,G}^2,$$
where $P$ denotes orthogonal projection in $G$. Use the open branch where the minimum is nondegenerate and unique. Further nonsingularity tests below are part of the class. No origin, external embedding or choice of coordinates enters. Nonemptiness for genuinely contorted surfaces is proved below.

Put $P=P_L$ and set
$$
 C_1=P C\,\overline{(1-P)},\qquad
 H=\tfrac12(AC_1+(AC_1)^\dagger),\qquad B=A^{-1}H. \tag{1}
$$
A dagger on a sesquilinear form is its conjugate transpose as a form, independent of $G$. Both slots of $AC_1$ annihilate $L$ in their respective linear or conjugate-linear senses. One follows from $A(L,L)=0$, the other from the right projection. Thus $H$ descends to $Q=T/L$. Require the descended form nondegenerate. Since $L^{\perp_A}=L$, (1) gives
$$
 AB=(AB)^\dagger,\quad {\rm im}\ B=L,\quad \ker B=\overline L,
 \quad B\bar B=0 .
$$
In particular this is a genuine rank-two hook, not just a choice of an arbitrary Hermitian matrix on four labels.

## Momentum and angular momentum

A normalization and origin can be supplied intrinsically as follows. Use $j:Q\to T$ with image $L^{\perp_G}$. Require the cross-pairing of $L$ and $jQ$ under $h$ invertible. Set $s=j+D$ where $D:Q\to L$ is defined by
$$h(Dq,\overline{jr})=-\tfrac12 h(jq,\overline{jr}).$$
In the flat case $L$ is null for $h$ and $sQ$ is then null too. It is a genuine real origin splitting. The curved formula is a continuation rule for that origin, with no assertion that the raw average $h$ gives a flat twistor geometry.

On $Q$ average the alternating primed spinor form applied to $\pi_p(sq),\pi_p(sr)$. Require this alternating form nonzero. It normalizes spin frames on $Q$ and at flat geometry is the usual spinor form. In such frames identify $q$ with a lower primed spinor and identify $L$ with upper unprimed spinors by declaring $B\bar q=\epsilon^{AB}\bar q_B$. This rule is tensorial under changes of normalized frame. Then
$$
 P(q,\bar r)=-A(sq,B\bar r),\qquad
 2i\mu(q,r)=A(sq,sr).
$$
The first is independent of the splitting and Hermitian, hence a real Lorentz vector. The second is an arbitrary complex symmetric spinor whose pair with its conjugate is a real antisymmetric Lorentz tensor (six real components). There are no leftover complex charges: $A(L,L)=0$ and the cross block is fixed by $P$. In the reconstructed split space the standard cross Hermitian pairing and simple infinity bivector have exactly (1) as their hook. Under a real origin change $s(q)\mapsto s(q)+i x^{AA'}q_{A'}$, $x$ Hermitian, the change in $2i\mu$ is the sum of the two mixed terms $iA(xq,sr)+iA(xr,sq)$. This is the usual symmetrized momentum-translation shift with the above spinor conventions. This construction supplies real angular momentum with its ordinary origin freedom.

## Linearization and uniqueness of the branch

Take a smooth perturbation of a flat round sphere with $A=\lambda A_1+O(\lambda^2)$, where $A_1$ is the ordinary weak-field kinematical twistor with timelike momentum. At the flat limit write $L_*={\rm im}\ B_{\rm flat}$. In an ordinary origin splitting $A_1$ has zero $L_*L_*$ block and invertible cross block (momentum). Consequently $A_1$ is invertible, $L_*$ is isotropic and $A_1B_{\rm flat}$ is Hermitian with rank two. The hypothesis refers to the usual nonsingular-momentum part of the weak-field prescription.

For the proof only, normalize $A$ by the real scalar $\lambda$; this changes neither isotropy nor (1). In graph coordinates $Y:L_*\to T/L_*$, the linearization of the isotropy equation is $K Y+(K Y)^T$ with invertible cross block $K$. It is onto the symmetric matrices. By the implicit function theorem the isotropic planes are a smooth local family. At the limiting data the squared projection distance vanishes uniquely at $L_*$, with positive Hessian along this family since the projector embedding is immersive. The stationary point persists uniquely nearby. A competing global minimum away from it is impossible by compactness and continuation of a zero-distance candidate to distances tending to zero. Hence the selected plane is smooth and differs from $L_*$ by $O(\lambda)$. The singular subspace was also smooth because the two leading singular values are separated from the zeros.

At the limit the left and right projections leave $B_{\rm flat}$ unchanged. Equation (1) therefore yields $B=B_{\rm flat}+O(\lambda)$ and $AB=\lambda A_1B_{\rm flat}+O(\lambda^2)$. All other stated invertibility tests follow by continuity, using $H/\lambda$ for the quotient test. The origin and alternating form converge to genuine flat choices. Thus both extracted charges are the Penrose charges to first order. At exact flat space use the flat hook. This argument neither promises continuity along arbitrary singular momentum directions nor requires one in the stated class.

## Nonempty contorted examples

Take a unit round sphere in the static, spherically symmetric Schwarzschild collar of small mass $\lambda>0$ at fixed time. Retain its round metric and both second fundamental forms. Change only its normal boost connection by $\alpha=\lambda^2 *df$ with a real smooth nonconstant function $f$ on the sphere. Signs of $\alpha$ can be fixed by the spin connection convention below. These are actual surface data: in a normal tube with normal coordinates $y^I$ choose the tangential metric to first order by the two second fundamental forms, and in the normal metric use
$dy^I+\Gamma^I{}_{J i} y^J dx^i$ with the prescribed Lorentz normal connection $\Gamma$. Along $y=0$ the mixed derivatives give precisely the normal connection by the metric connection formula. This is a smooth Lorentz metric in a smaller tube. No vacuum condition is imposed on that extension. Relative to the unmodified collar all changed data are second order. At first order one may smoothly fill the original spherical collar by a regular weak spherical source of mass $\lambda$ (or use the linear surface integral directly). By the weak-field charge law its four-momentum to first order is rest mass with zero spatial momentum. For a direct filling, replace the Schwarzschild mass function inside by $\lambda$ times a smooth radial cutoff zero near the centre and one near the sphere, using the Einstein tensor for the source. The linear energy surface flux is the Schwarzschild mass and spherical symmetry eliminates spatial momentum.

For clarity check the twistor equation and the failure of constant pairing explicitly. Identify primed covariant spinors with two-component columns by the future unit time normal. Use local orthonormal tangent directions $1,2$ and radial direction $3$, represented by $X,Y,Z$ Pauli matrices in a spin frame. Normalize the second twistor component so the tangential equation reads $D_j\omega=-i\sigma_j\pi$, $j=1,2$. Equivalently $(D_1-iZ D_2)\omega=0$ and $\pi=iX D_1\omega$. Overall common real soldering factors only rescale $\pi$ and the local hook convention together. The local Hermitian form is the cross pairing $\omega^\dagger\pi+\pi^\dagger\omega$ on the diagonal.

The intrinsic connection is unchanged. The isotropic radial shape change contributes $(icY,-icX)$, with $c$ real, since rotations of the 13 and 23 planes lift to these spin generators up to a common real factor. The time shape remains zero. A normal boost acts by $Z/2$. Multiply a flat solution by $e^{i\lambda^2 f/2}$. On removing that phase the changes in its two derivatives are
$$
 W_1=icY+(iaI-bZ)/2,\quad W_2=-icX+(ibI+aZ)/2,\qquad
 (a,b)=\lambda^2(f_1,f_2).
$$
Here $(*df)_1=-f_2$, $(*df)_2=f_1$. Direct multiplication gives
$$ W_1-iZW_2=0,\qquad iXW_1+(iXW_1)^\dagger=-aX-bY.$$
The phase therefore identifies the full solution spaces in both directions. The flat sphere kernel consists of restrictions of four flat twistors, as follows also by solving the two uncoupled spin-weight edth equations with only the lowest spin-half harmonics in their kernels. Evaluation remains invertible by its triangular form with a scalar phase on the diagonal. For a constant flat spinor with $\pi=0$, the changed pairing vanishes at an extremum of $f$ but is nonzero for a suitable constant spinor at any chosen point with $df\ne0$. Thus these examples are contorted in precisely the sense asked. The change does not affect the first-order mass test.

The prescription is natural under oriented, time-oriented isometries of the surface data with their spin lift: it uses evaluation, normalized integrals, a unique invariant minimum and tensorial operations. It is one possible rule, without a claim about positivity for arbitrary strong fields, uniqueness among all prescriptions, or extension to null momentum.
