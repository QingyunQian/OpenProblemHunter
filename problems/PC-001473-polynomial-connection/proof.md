# Gauging polynomial shifts and local frames with a finite polynomial multiplet

## Local representation

Let V be the chosen space of polynomials in y, closed under the required translations and rotation subgroup K of $O(d)$. Include constants. The affine group element $g=(R,a)$ acts by $\rho(g)P(y)=P(R^{-1}(y-a))$. This is an honest representation, with translation generators $-\partial_{y^i}$. Use the semidirect product with the additive V. The commutator of a translation and a polynomial shift is the shift by the negative derivative, with rotations acting by the corresponding vector field. Time translations commute with these static generators. The construction gauges the Lie algebra. Constant phases can be compactified modulo $2\pi$ since that lattice is invariant. No invariant lattice of arbitrary higher coefficients is assumed.

Use a spacetime manifold with a nowhere vanishing clock one-form n and a spatial affine connection $A=(\omega,b)$ transforming by $A'=gAg^{-1}-dg\,g^{-1}$. In homogeneous coordinates its blocks are $(\omega,b;0,0)$. Introduce an affine origin $X'=RX+a$, so $e=dX+\omega X+b$ transforms by R. Require $(n,e)$ invertible. If internal local time translations are desired write $n=dX^0+b^0$ with opposite shifts of $X^0,b^0$ by h and $-dh$. Spacetime coordinate changes act by pullback on all objects. Thus torsion $de+\omega\wedge e$ and clock torsion are allowed. No identification of gauge translations with diffeomorphisms on a curved background is used.

Write $D=d+\rho_*(A)$ and $\mathcal R=D^2$. Let the matter phase multiplet be $\Theta\in V$ and the additional gauge potential a V-valued one-form B. Under $(g,\lambda)$ set
$$\Theta'=\rho(g)\Theta+\lambda,\qquad
 B'=\rho(g)B+D'\lambda.$$
Composition follows from $D'\rho(g)=\rho(g)D$. Matter of unit phase has field $\exp[i\Theta(X)]$ and gets the local phase $\lambda(X)$. Higher coefficients provide auxiliary phase fields. The following two covariants transform homogeneously by $\rho(g)$,
$$U=D\Theta-B,\qquad H=DB-\mathcal R\Theta=-DU.$$
In particular the term containing curvature cancels both the rotational and the translational obstruction in $D^2\lambda$. Pure gauge curvature DB alone would fail. One can put an independent compensator in H transforming like $\Theta$ if desired.

## Action and flat limit

For any covariant P define $\widehat P(y)=P(X+y)$. This now transforms by K alone. Use the positive norm given by the sum over Taylor orders of squared Euclidean derivative tensors at zero, with positive weights. Contract spacetime indices in the frame $(n,e)$ with inverse signature $(-,+,\ldots,+)$. Integrate
$$-\tfrac12(\widehat U_\mu,\widehat U^\mu)-\tfrac1{4g_B^2}(\widehat H_{\mu\nu},\widehat H^{\mu\nu})$$
against the frame volume. Both terms are exactly invariant. K-invariant geometrical kinetic terms may be added. This is a compensator theory, not a claim of a minimal massless tensor gauge sector on arbitrary manifolds.

In the gauge $X=0$ take $e^i=dx^i$, $n=dt$, $\omega=B=0$. Then $D_i=\partial_i-\partial_{y^i}$, $D_t=\partial_t$. Background-preserving shifts solve $D\lambda=0$, exactly $\lambda=P(x+y)$ with $P\in V$ on a connected simply connected flat patch. Hence $\theta=\Theta(0)$ shifts by $P(x)$, and global spatial translations and rotations accompanied by frame restoration act on these shifts by the specified pullback. The spatial norm contains $(\partial_i\theta-\partial_{y^i}\Theta(0))^2$. For the full degree-m space, iteratively constraining the lower symmetric jets of U to vanish in this flat sector makes $\Theta$ the order-m Taylor jet of $\theta$, leaving the order-$(m+1)$ spatial derivative. This illustrates the familiar scalar limit. For a restricted space retain the multiplet, without imposing incompatible jet constraints. Global holonomy may reduce residual rigid shifts.
