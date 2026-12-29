# A constrained loop condensate with a partially massless phase mode

Here is a mean string field realization. The matter variables are fields on **closed oriented loops**, with a hard joining rule and a constraint on their response to attaching area. A de Sitter tensor gauge potential is not a microscopic variable. The hard constraints and the stiffness ratio are model choices. I use a symmetry-breaking saddle, equivalently the ordered large-stiffness limit, and derive its local Goldstone sector. This is an existence construction in an extended-object EFT.

## 1. Charged fields and order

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
This restricts one ambient component per area element and is independent of the choice of charge. These rules can be imposed directly on loop variables: joining is an equality of normalized phases for every charge, and (2) says that the infinitesimal plaquette phase vanishes for the charge dual to the ambient normal there. There are no open-string endpoints. At $\rho=0$ the phase label is immaterial.

The one-form symmetry shifts $\ell(C)$ by $\oint_C b$ with $db=0$ for a $V$-valued flat one-form. It leaves every plaquette derivative fixed. Exact $b$ acts trivially. The operational symmetry defect on a closed codimension-two surface $\Sigma$ acts on a linked loop by
$$
         \Psi_q(C)\longmapsto
         e^{i q_A a^A\,{\rm Link}(\Sigma,C)}\,\Psi_q(C),\qquad a\in V .
 \tag{3}
$$
Indeed on the complement one uses a closed shift with period $a$ around a meridian, or defines the action directly by signed intersection with a bounding hypersurface. Local linking tests suffice. Smooth flat shifts on the *whole* simply connected spacetime have no periods. The defect formulation is important for this reason.

Define $F_{\mu\nu\rho}=e_{\rho A}f_{\mu\nu}^A$, $F_\mu=F_{\mu\nu}{}^\nu$. In mostly-plus signature the density, with the invariant volume understood, is
$$
 N\left[-\tfrac12(\partial\rho)^2-\tfrac{\lambda}4(\rho^2-v^2)^2
 -\tfrac{\rho^2}{4}\left(F_{\mu\nu\rho}F^{\mu\nu\rho}-2F_\mu F^\mu\right)\right],
 \qquad v,\lambda,N>0 . \tag{4}
$$
Only the phase part uses the area derivative, evaluated with the marked point held fixed. It can equally be computed from $-i\partial_{q_A}\delta_{\mu\nu}\Psi_q|_{q=0}=\rho f_{\mu\nu}^A$, with $\delta_{\mu\nu}$ the oriented area derivative. Thus (4) is a local stiffness for motion and deformation of the charged loops. In particular temporal plaquettes are included. The joining constraint makes this contribution independent of which parent loop through the point is used. The two contractions are tied deliberately. One-form symmetry alone would not fix their ratio.

At the ordered saddle $\rho=v$, $f=0$, the modulus of the loop order parameter is $v$ independent of size after local line normalization. On an annulus surrounding the symmetry defect, flat condensates are distinguished by the arbitrary vector period $a_0$ of $\ell$. On a once-winding loop the order is $v e^{iq\cdot a_0}$. Choosing a saddle fixes this period and (3) translates it. All nonzero translation directions are detected by some $q$. In contrast zero modulus gives zero charged order. This is a higher-form order test, not a claim that a local gauge-variant field has an expectation value.

More precisely one can fix a period by boundary conditions, work with a UV regulator and take $N\to\infty$ at fixed loop before testing arbitrarily large loops in the chosen sector. Action (4) scales as $N$. About the saddle the canonically normalized nonzero fluctuations have $O(1)$ variance in the regulated free theory, hence the phase variation of any fixed smeared loop is $O(N^{-1/2})$. Its exponential has expectation tending to the saddle character, by the Gaussian characteristic function, and the amplitude fluctuation is also $O(N^{-1/2})$. Removing the selecting source after the stiffness limit gives the nondecaying order above. This specifies the order of limits. Finite-stiffness infrared fluctuations and a finite-volume symmetric average need not give that result. The radial mass squared is $2\lambda v^2$ and the phase stiffness is $Nv^2$. One can freeze the radial field in the London limit.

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

## 3. Ward identity and current multiplet

At constant modulus define
$$
 G_{\mu\nu\rho}=F_{\mu\nu\rho}-g_{\nu\rho}F_\mu+g_{\mu\rho}F_\nu.
$$
The variation of the phase density with respect to $f^A$ is $-Nv^2 e_A^\rho G_{\mu\nu\rho}/2$. Implement (2) with a two-form multiplier, normalized so that the first-order current is
$$
 {\cal J}^A_{\mu\nu}=Nv^2(e^{A\rho}G_{\mu\nu\rho}+X^A B_{\mu\nu}).
$$
Variation with respect to the unconstrained representatives $A$ gives $\nabla^\mu{\cal J}^A_{\mu\nu}=0$. A charged line insertion adds a source of strength $q$ supported on that line. Integrating the sourced equation over a transverse disk gives the flux generating (3), up to the orientation sign. This checks that the claimed charge acts on the actual degrees of freedom of (4).

In the absence of the insertion, project $df=0$ tangentially and normally, using (2). This gives
$$
             \nabla_{[\lambda}F_{\mu\nu]\rho}=0,\qquad
             F_{[\mu\nu\rho]}=0.
$$
In particular $\nabla^\mu G_{\mu\nu\rho}$ is symmetric in its last two indices. Indeed the antisymmetric difference from the first term is $-\nabla^\mu F_{\nu\rho\mu}=\nabla_\nu F_\rho-\nabla_\rho F_\nu$, canceled by the trace terms. The tangential projection of current conservation is
$$
              \nabla^\mu G_{\mu\nu\rho}+B_{\rho\nu}=0 .
$$
Hence $B=0$. The normal equation then gives $g^{\mu\rho}G_{\mu\nu\rho}=(D-2)F_\nu=0$, since $H\ne0$. Therefore the free equations are
$$
            \nabla^\mu F_{\mu\nu\rho}=0,\qquad F_\mu=0.
$$
Closure gives divergence freedom on the third slot too by contraction. The electric tensor current is $F$ up to normalization. Its two-form components paired with the reducibility scalars $X^A$ are $e^{A\rho} F_{\mu\nu\rho}=f^A_{\mu\nu}$. The magnetic $(D-3)$-form symmetry has tensor current $\star F$ dualized on the first pair, with ordinary components $\star f^A$. The integrated electric and magnetic fluxes are proportional to $\int_{\Sigma_{D-2}}\star f^A$ and $\int_{\Sigma_2}f^A$. The magnetic law is the loop closure identity. The electric symmetry was the one used to form the condensate.

## 4. Physical sector

In the ordered limit the quadratic phase action is exactly the spin-two partially massless curvature action [Hinterbichler and Joyce, Eqs. (3.1)–(3.10)](https://arxiv.org/pdf/2507.15932), rescaled by $Nv^2>0$. Thus the Fierz–Pauli mass parameter is $(D-2)H^2$, on the unitary scalar-gauge line. In particular there is no timelike ambient Maxwell ghost. The constraint and the trace subtraction are both essential for that conclusion.

For a mode count, the trace constraint gives $\nabla^\mu h_{\mu\nu}=\nabla_\nu h^\mu{}_\mu$. One may set the trace to zero locally by the scalar transformation, solving $(\Box+DH^2)\lambda_0=-h^\mu{}_\mu$. This leaves a transverse traceless wave equation from the divergence of $F$, with one residual scalar wave redundancy. There are $D(D+1)/2-D-1-1=D(D-1)/2-2$ physical polarizations, equivalently a transverse symmetric traceless spin-two and a vector of $SO(D-2)$. In four dimensions these are helicities $\pm2,\pm1$. The finite-dimensional reducibilities do not change the local count. The free phase modes survive canonical normalization as $N\to\infty$. Couplings to a fluctuating radial mode are suppressed by inverse powers of $\sqrt N$ at fixed $v$.

## Relation to earlier work and scope

[Iqbal and McGreevy](https://arxiv.org/abs/2106.12610) developed a mean string field description of broken one-form symmetries. [Partially massless charges](https://arxiv.org/abs/1507.00355) and the [free PM tensor currents](https://arxiv.org/pdf/2507.15932) are known. The new input is the ambient charged loop multiplet with a **normal plaquette constraint**. It converts the holonomy ambiguity of the joining field into one scalar PM gauge transformation. The current derivation checks that this restriction is compatible with charged line defects.

This is a tuned, constrained string Landau theory. It gives the spin-two ordered phase and its Goldstone dynamics in the stated stiff limit. It makes no assertion of a generic finite-stiffness transition, a microscopic UV completion, a compact vector charge lattice or a higher-spin generalization.
