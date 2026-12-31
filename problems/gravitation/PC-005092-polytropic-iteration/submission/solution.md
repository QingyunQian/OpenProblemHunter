# PC-5092 · Local geometric convergence of the Einstein–Vlasov mass-normalized iteration

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Mass-preserving iteration convergence and dynamical stability in Einstein-Vlasov](https://openrsi.foundation/openrsi-physics/commons/p/PC-005092/)

**Partial result**

I prove local geometric convergence in a weighted uniform norm for weakly relativistic equilibria with $\Phi=L^\ell(1-E/E_0)_+^k$, integer $\ell\ge0$ and $1<k<7/2+3\ell$. This includes anisotropic and isotropic profiles. The proof constructs the branch at fixed ADM mass. In the Newtonian limit the normalization removes the unique expanding radial mode, and the strict spectral gap persists for the full lapse and pressure map.

No damping or mixing of successive steps is required. In the norm used here nearby trials may have small density and pressure tails outside the equilibrium surface.

## 1. Regime and topology

Fix $M>0$. Use the profile
$$
 \Phi(E,L)=L^\ell(1-E/E_0)_+^k,\qquad
 \ell=0,1,\ldots,\qquad 1<k<7/2+3\ell.
$$
The multiplicative normalization after each step is as in the question. Set $\eta=(1-E_0^2)/2>0$, $R=M/\eta$, $x=r/R$. For all sufficiently small $\eta$ there is a locally attracting regular equilibrium with matter radius $R$. Use the norm
$$
 \|(D,P)\|=\sup_{x\ge0}(1+x)^4 (|D(x)|+|P(x)|),\qquad
 (D,P)(x)=\frac{4\pi R^3}{M}(\rho,p)(Rx)
$$
on continuous pairs. All regular nonnegative trial pairs of mass $M$ sufficiently close to this equilibrium in that norm converge geometrically to it. This includes trials without a common support condition. The statement concerns each fixed $\eta$, with $E_0$ held fixed throughout the iteration.

## 2. A scalar form of the map

Put $u=(\log E_0-\mu)/\eta$ in the Banach space of bounded continuous functions on $[0,\infty)$ with sup norm. Given a pair, this is
$$
 F_\eta(D,P)(x)=\frac{\log(1-2\eta)}{2\eta}
   +\int_x^\infty\frac{m(t)+t^3P(t)}{t^2(1-2\eta m(t)/t)}\,dt,
 \qquad m(t)=\int_0^t y^2D(y)\,dy.                                \tag{1}
$$
This map extends $C^1$ through $\eta=0$ near bounded pairs. Indeed $m(t)=O(\min(t^3,1))$ and the pressure part of the integrand is bounded by a constant times $t/(1+t)^4$. The denominator is uniformly separated from zero. The constant term limits to $-1$.

Write $B_\eta(u)$ for the normalized matter pair. Set $n=k+\ell+3/2$, $\alpha=2\ell$. In a sup neighborhood of the limiting fixed point constructed below, its unnormalized components, after canceling a common positive constant, are
$$
 D_*=x^\alpha u_+^n A(\eta u_+),\qquad
 P_*=\eta x^\alpha u_+^{n+1} C(\eta u_+),                            \tag{2}
$$
where $A,C$ are smooth near zero and $A(0)>0$. Divide both by $\int t^2D_*(t)dt$. To see (2), the momentum integrals have the factors $\sqrt{1+|v|^2}$ and $v_r^2/\sqrt{1+|v|^2}$ respectively, with $L^\ell=r^{2\ell}|v|^{2\ell}\sin^{2\ell}\theta$. For $z=\eta u>0$ substitute $|v|=\sqrt{e^{2z}-1}\,w$, $0\le w\le1$. The cutoff base equals
$$
 1-e^{-z}\sqrt{1+(e^{2z}-1)w^2}
 =\frac{(1-e^{-2z})(1-w^2)}{1+e^{-z}\sqrt{1+(e^{2z}-1)w^2}} .
$$
After extracting powers of $z$, all factors except the fixed integrable angular and $w$ weights are smooth through zero, with positive bases for fractional powers. There is an extra power of $z$ for pressure. This also gives a formal smooth continuation of $A,C$ to negative arguments as needed for the implicit function theorem.

The limiting $u$ equals $1/x-1$ for $x\ge1$, hence nearby inputs to (2) are negative for $x\ge2$. The powers in (2) are $C^1$ at zero and the mass divisor is positive near that point of function space. Thus $B_\eta$ is jointly $C^1$ to the pair space, including the moving surface. The scalar iteration is $T_\eta=F_\eta B_\eta$. The pair iteration in the question is $B_\eta F_\eta$.

## 3. Radial ground state in the limit

Consider the quotient
$$
 \frac{\int_0^1 x^2|w'|^2\,dx}
 {(\int_0^1 x^{2+\alpha}|w|^{n+1}dx)^{2/(n+1)}}
$$
on nonzero radial $H_0^1$ functions on the three-ball. It has a nonnegative minimizer. Indeed $|w(x)|\le x^{-1/2}\|tw'(t)\|_2$ by integration from one. The weighted denominator integral is uniformly small near zero on bounded sets since $n<5+2\alpha$. On every interval away from zero use one-dimensional compactness. Minimize with denominator fixed and take the absolute value.

The Euler equation is
$$
 -(x^2 w')'=a x^{2+\alpha}w^n,\qquad w(1)=0,\quad a>0 .
$$
The integration constant at zero vanishes by finite energy. For detail on central regularity, a bound $O(x^{-b})$ starting at $b=1/2$ gives $w'=O(x^{1+\alpha-nb})$ by integration. If $nb>2+\alpha$ the new exponent is $nb-2-\alpha$, strictly smaller. This iteration terminates since $1/2<(2+\alpha)/(n-1)$. Equality at the integration threshold only gives a logarithm, replaceable by any small positive exponent before the next step. Hence $w$ is bounded and $w'(0)=0$. Integration now gives strict positivity in the interior and $w'(1)<0$.

Rescale the amplitude to obtain $u$ with $-u'(1)=1$. Then
$$
 -\Delta u=\kappa x^\alpha u^n,\qquad
 \kappa=\left(\int_0^1 x^{2+\alpha}u^n dx\right)^{-1}.
$$
Extend $u$ by $1/x-1$ outside. Equations (1)–(2) show $T_0u=u$.

## 4. The radial spectral gap

On the unit ball let $G$ denote the radial Dirichlet inverse of $-\Delta$. Explicitly
$$
 Gf(x)=\int_x^1 t^{-2}\int_0^t y^2 f(y)\,dy\,dt .
$$
The derivative of $T_0$ at $u$ vanishes outside the ball because the normalized mass derivative is zero and the density derivative there vanishes. Inside it is
$$
 Kh=Lh-u\,n\kappa\int_0^1 x^{2+\alpha}u^{n-1}h\,dx,
 \qquad Lh=n\kappa G(x^\alpha u^{n-1}h).                         \tag{3}
$$
In particular $Lu=nu$, $Ku=0$. Both the restriction map in (3) followed by zero extension for $K$ and the interior $L$ are compact on their continuous-function spaces by the integral formula.

Use the radial Dirichlet energy inner product. The operator $L$ is positive and self-adjoint there, as
$$
 (h,Lg)_E=n\kappa\int_0^1 x^{2+\alpha}u^{n-1}\bar h g\,dx.
$$
For $h\perp_E u$, the second variation of the minimized quotient gives
$$
 (h,Lh)_E\le (h,h)_E .
$$
Indeed orthogonality kills the first variation of the denominator, and differentiating twice yields precisely the coefficient $n\kappa$. Complex perturbations follow by separating real and imaginary parts.

There is no regular radial Dirichlet eigenfunction $Lh=h$. The regular solution of the linearized equation is unique up to scaling, by the twice-integrated radial ODE with prescribed central value (a contraction near zero, followed by ordinary uniqueness). Differentiating the local scaling $b^{(2+\alpha)/(n-1)}u(bx)$ gives such a solution on the interior,
$$
 h_*=\frac{2+\alpha}{n-1}u+xu' .
$$
It has nonzero central value and $h_*(1)=-1$.

Now any nonzero eigenvalue $\xi$ of $K$ has a regular eigenvector supported in $[0,1]$. Project that eigenvector orthogonally off $u$ in energy. The projection is nonzero since $Ku=0$, and (3) gives an $L$ eigenvector of eigenvalue $\xi$ there, because $Lu=nu$. Hence $0<\xi<1$. Compactness implies $\operatorname{spr}(DT_0(u))<1$ on the full scalar sup space. The rank-one subtraction in (3) need not be an energy-orthogonal projection. Only its range matters.

## 5. Return to the full iteration

The implicit function theorem applied to $u-T_\eta u=0$ gives a nearby branch $u_\eta$. At positive $\eta$ the normalized matter is nonnegative and (1) gives a decreasing lapse variable wherever enclosed mass is positive. It starts positive and crosses zero once. Beyond that surface $m=1$, $P=0$, so $\mu=\frac12\log(1-2\eta/x)$ there. The equation $\mu=\log E_0$ fixes the surface at $x=1$. The denominator in (1) is positive. The moments come from one fixed amplitude multiplying the conserved-energy and angular-momentum profile, which gives a static Vlasov distribution.

By the spectral radius formula some fixed power of $DT_0(u)$ has operator norm less than one. By joint $C^1$ continuity the same power of the scalar iteration is a contraction on a sufficiently small closed ball about $u_\eta$ for small positive $\eta$. Intermediate iterates are defined there by continuity after shrinking the ball, and are locally Lipschitz. This proves geometric convergence of all iterates. Applying $F_\eta$ once to a nearby mass-$M$ pair enters this neighborhood, and applying $B_\eta$ transfers convergence to the stated pair norm.

The map replaces the velocity distribution at each step and renormalizes it. This proof controls no nonlinear evolution of dynamically accessible perturbations. In particular, the spectral gap of (3) is a property of the numerical iteration. The stability implication in the question remains unsettled.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005092/)

[Steady states of the spherically symmetric Vlasov-Poisson system as fixed points of a mass-preserving algorithm](https://arxiv.org/abs/2412.01544), Sections 2–3 and Theorem 5.2, gives the Newtonian fixed-point approach. [Stability for the spherically symmetric Einstein-Vlasov system](https://arxiv.org/abs/1205.6198) treats a dynamical coercivity problem. The elliptic facts used below are proved within the radial class. The new application here is to contraction of a power of the relativistic, mass-normalized map.
