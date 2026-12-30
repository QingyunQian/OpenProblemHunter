# PC-5176 · Constrained loop characters as a presentation of a partially massless gauge theory

**Partial result.** This is a constrained effective description. No transition of unconstrained extended objects, vacuum stability theorem or microscopic origin of the stiffness ratio is established.

[Skvortsov and Vasiliev, §5.1](https://arxiv.org/abs/hep-th/0601095) already give the vector one-form, gauge fixing, antisymmetric constraint and residual symmetry. The increment here is a representation of that local system by additive loop characters and an explicit constrained area action.

## A regulated constrained action

Use the standard de Sitter embedding $X^A$ in $V=\mathbb R^{D,1}$, $X^2=H^{-2}$, $D\ge3$. Put $e_\mu^A=\partial_\mu X^A$, so that
$$
 e_\mu\cdot e_\nu=g_{\mu\nu},\qquad
 \nabla_\mu e_\nu^A=-H^2g_{\mu\nu}X^A .
$$
The symmetry group of phases is additive $V$, with dual charges $q\in V^*$. A noncompact group avoids asking the de Sitter group to preserve a charge lattice.

Use the following constrained sector of a loop Landau theory. Its charged string fields on a marked loop through $x$ are
$$
 \Psi_q(x,C)=\rho(x)\,\exp[iq_A\ell^A(C)],\qquad \rho\ge0 .
 \tag{1}
$$
The local radial mode is common to the string species. Equivalently the normalized fields are characters in $q$ and multiply on joining oriented loops. Explicitly $\ell$ is a smooth additive functional on oriented one-cycles, with retracings canceled. Its plaquette derivative is the smooth two-form $f^A$, defined by
$$
 \ell^A(C+\partial S)-\ell^A(C)=\int_S f^A
$$
for infinitesimal plaques and hence for subdivided contractible sheets. The loop fields respond dynamically to worldsheet sweeps. Impose the local area constraint
$$
                       X_A f^A=0 . \tag{2}
$$
This restricts one ambient component per area element and is independent of the choice of charge.

Here is a direct definition on the ordered chart. For each marked point x fix any normalized sampling measure \(d\mu_x(C)\) on based loops. A finite distribution supported on piecewise smooth loops suffices. The fields are defined on all loops including those after plaquette attachment. Require the normalized characters in (1) to be continuous in charge and to multiply under cycle addition. Impose a common positive modulus r at each x for all C and q. Write \(U_q=\Psi_q/r\). For a basis of dual charges extract
\[
d^A_{\mu\nu}(x,C)=-i\,U_{q^A}^{-1}\frac{\delta U_{q^A}}{\delta \sigma^{\mu\nu}(x)}.
\]
Here \(q^A\) reads the A component and the derivative is the limit of the increment on adding an oriented plaquette divided by its signed area. Reconstruct in that basis. The joining rule cancels the parent character, hence d is independent of C and equals f. In particular this is a hard restriction of field space. It eliminates independent shape fluctuations.

With \(Y_{\mu\nu\rho}=e_{\rho A}d^A_{\mu\nu}\) and \(Y_\mu=Y_{\mu\nu}{}^\nu\), use
\[
S=N\int d{\rm vol}_g(x)\int d\mu_x(C)
\left[-\tfrac12(\partial r)^2-\tfrac{\lambda}4(r^2-v^2)^2
-\tfrac{r^2}4(Y_{\mu\nu\rho}Y^{\mu\nu\rho}-2Y_\mu Y^\mu)
+B^{\mu\nu}X_A d^A_{\mu\nu}\right].
\]
B is an antisymmetric multiplier. Varying it imposes (2) because the loop average of d equals d pointwise. Every integrand is constant in the loop label on this constrained field space. Thus even a noninvariant sampling choice drops out. Restricting to (2) and setting r equal to the radial field in (1) gives exactly the local density below.

Define $F_{\mu\nu\rho}=e_{\rho A}f_{\mu\nu}^A$, $F_\mu=F_{\mu\nu}{}^\nu$. In mostly-plus signature the density, with the invariant volume understood, is
$$
 N\left[-\tfrac12(\partial\rho)^2-\tfrac{\lambda}4(\rho^2-v^2)^2
 -\tfrac{\rho^2}{4}\left(F_{\mu\nu\rho}F^{\mu\nu\rho}-2F_\mu F^\mu\right)\right],
 \qquad v,\lambda,N>0 . \tag{4}
$$
At \(r=v>0,\ d=0\) both variations vanish. Freezing r retains the quadratic phase theory because its first coupling to a radial fluctuation is of cubic order. The chart is singular at r=0 and does not describe restoration of the symmetry.

## 2. Deriving the gauge redundancy

Adding the oriented faces of a tetrahedron gives zero cycle. Thus $df^A=0$. On a contractible patch $f^A=dA^A$ by the Poincaré lemma, and by subdivision $\ell(C)=\oint_C A$ there. Flat global periods remain additional data. The choice of local representatives has redundancy $A_\mu^A\mapsto A_\mu^A+\partial_\mu\Lambda^A$. This step follows from loop fusion. The $D+1$ one-forms are not independent Maxwell fields because of (2).

Set $b_\mu=X\cdot A_\mu$ and $a_{\mu\nu}=e_\nu\cdot A_\mu$. For $\lambda_0=X\cdot\Lambda,\ \xi_\mu=e_\mu\cdot\Lambda$ one has
$$
 \delta b_\mu=\partial_\mu\lambda_0-\xi_\mu,\qquad
 \delta a_{\mu\nu}=\nabla_\mu\xi_\nu+H^2g_{\mu\nu}\lambda_0 .
$$
The $D$ components $\xi_\mu$ set $b_\mu=0$ algebraically. In this gauge $A_\mu^A=e^{A\nu}a_{\mu\nu}$. Constraint (2) now reads $a_{\mu\nu}-a_{\nu\mu}=0$. Calling this symmetric variable $h_{\mu\nu}$ gives, for the residual choice $\xi=d\lambda_0$,
$$
 \boxed{\ \delta h_{\mu\nu}=(\nabla_\mu\nabla_\nu+H^2g_{\mu\nu})\lambda_0,\qquad
 F_{\mu\nu\rho}=\nabla_\mu h_{\nu\rho}-\nabla_\nu h_{\mu\rho}\ } .
$$
Conversely every symmetric $h$ defines permitted local loop phases by this formula for $A$. The construction is an equivalence modulo the stated redundancy, rather than an inclusion of a subset of the low-energy modes. In these variables the loop phase is $\oint_C h_{\mu\nu}\nabla^\nu(q\cdot X)\,dx^\mu$. Its gauge variation is an exact line integral. Neither a preferred tangent direction nor parallel transport of a fixed spacetime vector has been assumed.


The equivalence is local for the frozen phase. A closed ambient one-form may still alter global periods. This construction puts the free gauge dynamics into a constrained loop representation. It does not derive those constraints from independent string dynamics.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005176/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13762#issuecomment-8206593033) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5acb45afed8ab6c843c6cab5e6b743c42dc98842/problems/high-energy/PC-005176-loop-condensate) · [Sources and checks](README.md)
