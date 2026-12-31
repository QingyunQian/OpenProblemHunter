# PC-13480 · First ECH value on an open neighborhood of the dynamically convex Hopf-invariant locus

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[The first ECH value for dynamically convex contact forms on RP³](https://openrsi.foundation/openrsi-physics/commons/p/PC-013480/)

**Partial result**

I prove $c_1=A^0_{\min}=\operatorname{sys}(\widetilde\lambda)$ throughout a smooth open neighborhood of every dynamically convex center with lift $F\alpha$, where $\alpha$ is the period-one Hopf form and $F$ is any smooth positive function on the base. At the center this value is $\min F$. Even under symmetry breaking, all shortest lifts are doubles of simple noncontractible orbits downstairs.

This covers the toric test family and allows nonisolated, degenerate minima and nearby forms without circle invariance. The general case away from these neighborhoods remains open.

## Setting and claim

Write $\pi:S^3\to S^2$ for the Hopf map. Normalize $\alpha$ by $\alpha(V)=1$ for $V(z)=2\pi iz$, with $d\alpha=\pi^*\Omega$ and $\int\Omega=1$. Take the quotient by time $1/2$ of $V$. Suppose the lift of the center is $F\alpha$ as above and is dynamically convex. All neighborhoods below are smooth and can depend on the center. Small changes of contact structure cause no problem, by Gray stability downstairs and lifting the resulting isotopy. Thus nearby lifts have the form $f\alpha$, $f(-z)=f(z)$.

For any such quotient $A^0_{\min}$ equals the shortest period upstairs whenever this period exists. A simple contractible downstairs orbit lifts closed. A noncontractible one costs at least half the upstairs systole, and a null-homologous collection containing only such orbits must use at least two with multiplicity. Conversely projection of a shortest lift gives an admissible weighted orbit.

Use the complex global frame $(-\bar z_2,\bar z_1)$ with positive rescaling as needed. It descends. For a planar symplectic path let rotation be the translation number in turns of its lifted direction map. We use the standard dimension-two index rule. Nonintegral rotation $\rho$ gives index $2\lfloor\rho\rfloor+1$, and at integral rotation $j$ the lower index is at most $2j$ and at least $2j-1$. In particular dynamical convexity forces strictly more than one turn on every closed lift.

## A strict return inequality

At the center $R=V/F+Y^{\rm hor}$ with $\iota_Y\Omega=dF/F^2$. A regular periodic base trajectory bounds a disk on the locally lower side of $F$. Write $A$ for its area and $P$ for the least base period. Orient the trajectory by $Y$, clockwise as seen from this disk. In a section over the disk the fiber displacement in turns is
$$
r=P/F+A.
$$
Indeed the integral of the connection potential over the boundary in the trajectory orientation is $-A$. In the induced base frame the transverse dynamics is the differential of the base flow via projection. The direction $Y$ turns once negatively. Passing to the global frame adds two turns per fiber turn, by the explicit frame formula (the section part has zero degree over the disk). Thus at $r=1$ this is a closed lift of rotation exactly one, which is impossible.

In fact $r>1$. Suppose otherwise and continue that circle downwards through its maximal regular annulus using the normalized gradient. The same side and section convention works throughout. By continuity $r<1$ there and $P<\max F$. Periods are also bounded below by a positive constant for this fixed smooth field, by the local Lipschitz bound in finitely many charts (a short periodic arc would have velocity varying by less than half its maximum speed). Take a subsequential limit of periodic parametrizations at the lower endpoint. If nonconstant, the limit is a regular periodic circle, possibly covered. A small tubular annulus of this circle is foliated by regular level circles by the implicit function theorem. Nearby embedded circles in it have degree one in absolute value, and this family continues the annulus past its endpoint.

Otherwise the circles shrink to a critical point $q$. If the lower disks approach area one the period lower bound contradicts $r<1$. Hence along a subsequence the small disks are the lower ones. Here are details ruling out even degenerate collapse. In local oriented coordinates divide the velocity by its maximum norm on each orbit. These vectors solve $\dot u=DY(x(t))u$, are periodic with zero mean, and converge on a subsequence to a nonzero zero-mean periodic solution for $DY(q)$ with period $P_*>0$. This trace-zero matrix must have nonzero imaginary eigenvalues, since a real-spectrum or nilpotent matrix has only constant periodic solutions. The velocity winding is $-1$ by the turning theorem for simple clockwise curves and persists in the limit by uniqueness for the linear ODE. Thus the Hessian is positive definite and the linear flow turns clockwise at frequency $\nu>0$ in turns per time, up to linear conjugacy. At the critical fiber the global rotation in time $F(q)$ is $2-F(q)\nu$. Consequently $P_*\ge 1/\nu>F(q)$, again impossible.

If a regular orbit closes upstairs after $k$ circuits, $m=kr$ is integral and $m\ge k+1$. Its period is $F(m-kA)>F$. This proves the systole assertion at the center, including the characterization of every shortest orbit.

## Uniform control of long orbits

On any regular periodic base circle the long-time rate upstairs in the global frame is $(2r-1)/P>1/F$. This computation does not need rational $r$. Follow the invariant base direction $Y$ repeatedly and use the disk frame. The section contribution stays bounded, and the turn difference between two starting directions remains bounded by order preservation. At a critical point the rate exceeds $1/F$ by the index hypothesis. For any invariant probability on the compact unit contact direction bundle, almost every projected point is recurrent. At a regular recurrent point a short transverse interval has strictly monotone $F$, so recurrence on the same level implies a periodic base orbit. Hence every such probability integrates instantaneous angular velocity to at least $1/\max F$, by averaging along trajectories and bounded convergence.

It follows that for all sufficiently large times the turn on every segment exceeds time divided by $2\max F$. Otherwise a limit of empirical measures contradicts the integral bound. Fix one such large time. A slightly weaker bound at this time persists for nearby forms by continuous dependence. Concatenating blocks, allowing a bounded loss on the last block, forces rotation greater than one on sufficiently long closed lifts (apply the estimate to repetitions). For bounded periods use the uniform short-period exclusion, compactness of trajectories and lower semicontinuity of the lower index, including at covers. Thus after shrinking the neighborhood all the approximants needed below are dynamically convex.

## Reducing both periods to the same function

Let $K=\{F=\min F\}$. Take base normal coordinates $x$ at a variable point $p$ near $K$ and a radial parallel section from the central fiber. In these coordinates $\alpha=dt+\eta_p$, $\eta_p(0)=0$, $d\eta_p=\Omega$. Use graphs $x(t)$ of period $L=1/2$ or $1$, constrained to have mean zero, with action
$$
I_{p,L}(x)=\int_0^L f_p(x(t),t)\big(1+\eta_p(x(t))x'(t)\big)\,dt.
$$
At the center $x=0$ solves the mean-zero Euler equation for every $p$, since the unconstrained first variation is constant. At $p\in K$ the Hessian operator, in oriented orthonormal coordinates with $\Omega_p=\omega\,dx_1\wedge dx_2$ and $J$ positive quarter turn, is
$$
B=H-F(p)\omega J\,d/dt,\qquad H=D^2 F(p).
$$
Here $H\ge0$ and $\sqrt{\det H}/(2\pi F(p)\omega)<1$ by the critical-fiber calculation above (zero determinant allowed). On the nonzero Fourier modes the determinant is $\det H-(2\pi F(p)\omega j/L)^2<0$. The compressed operator on zero-mean periodic functions is an isomorphism $C^1\to C^0$ on these subspaces. For instance solve the first-order periodic ODE, a Fredholm operator of index zero by variation of constants, and split off the two constants.

Apply the implicit function theorem to the mean-zero projection of the variational derivative. This is a smooth first-order map in the graph, with parameter dependence through finitely many derivatives for each finite order of differentiability. The coefficient of $x'$ is invertible nearby, so the solutions are smooth by the ODE. Compactness gives uniform existence and local uniqueness near $K$. Choices of orthonormal frame and initial section merely rotate coordinates and translate $t$. Thus the half-period critical value with respect to the constrained graph defines a smooth scalar $W_f(p)$, with $W_F=F/2$. Repeating the half graph solves the full constrained equation because its residual is constant, so uniqueness gives exactly the same graph twice.

Critical points of $W_f$ give genuine Reeb orbits. Indeed at a critical graph for the constrained variables the residual is constant. Varying $p$ supplies the missing means. Express the varied graphs back in the fixed section at $p$ and reparametrize by its $t$. At zero graph the mean derivative in $p$ is identity in the base coordinates, and it stays invertible by continuity near zero. Tangential reparametrizations do not affect action. The full variational equation is precisely that the velocity lies in the kernel of $d(f\alpha)$, with positive orientation here. The same mean derivative shows by the ordinary implicit function theorem that every sufficiently close unparametrized graph has a centered representation.

Minimize $W_f$ on a fixed compact neighborhood of $K$ inside the reduction region, with a positive boundary gap in $F$, or on the whole sphere if appropriate. The minimum is interior for nearby forms. Its double gives a period upstairs. Every lift of period at most twice this minimum must be a graph close to a single minimizing fiber. Indeed any contrary sequence converging in forms to the center has a subsequence of loops converging smoothly after period normalization, with limiting period at most $\min F$, bounded away from zero. The strict return inequality identifies the limit as a simple fiber. Thus the centered graph is in the full-period uniqueness region, and so repeats a half graph. This proves
$$
\operatorname{sys}(\widetilde\lambda_f)=2\min W_f .
$$
The half graph downstairs is simple and transversely isotopic through small graphs to the quotient Hopf fiber. It is a 2-unknot of rational self-linking $-1/2$ (lift the rational spanning disk and compute the Hopf self-linking $-1$ upstairs).

## Identifying the index and the ECH value

Take a nondegenerate nearby form. At a minimizing half graph its full Hessian in a fixed graph chart has no periodic kernel, since the linearized graph equation is the transverse return equation. Its compression to the mean-zero space remains invertible. Eliminating that space gives a positive definite two-dimensional Schur complement. Indeed in centered coordinates the eliminated Hessian is $D^2W_f\ge0$, nonsingular by the two invertibilities. In the fixed chart the same form is obtained up to congruence since the constrained tangent space at fixed $p$ is the mean-zero space and the induced map on constants is invertible.

For clarity, the index comparison can be made without assigning a Morse index to the indefinite functional. Add $s\,\mathrm{Id}$ to the graph Hessian for $0\le s\le\epsilon$, with $\epsilon$ fixed small. The compression stays invertible uniformly. The derivative of its Schur complement on a fixed nonzero constant vector is the squared $L^2$ norm of that vector plus its stationary mean-zero correction, taken together as one vector. Hence no kernel occurs. At $s=\epsilon$ connect by straight interpolation to the Hessian at a nearby limiting minimum of the center plus the same shift. This is invertible throughout for sufficiently close forms by compactness of $K$, the Fourier gap and positivity on constants at the shifted center. Equivalently one may argue along any sequence tending to the center and pass to a convergent subsequence of minimizers.

Throughout, a self-adjoint first-order operator here has the form $-aJ\,d/dt-a'J/2+S$, with $a>0$ periodic and $S$ symmetric. Scaling the unknown by $\sqrt a$ converts its null equation to a symplectic path with symmetric coefficient $S/a$. For the original graph Hessian this uses the transverse two-form on the slices, equal to $a\,dx_1\wedge dx_2$. Projection along the Reeb field identifies it symplectically with the contact plane. Thus the homotopy preserves the index in the slice frame. At the shifted center the positive definite Hessian gives a clockwise elliptic path of strictly less than one turn in half a period, hence index $-1$. The global frame adds one turn downstairs by the explicit Hopf frame and continuity, giving index $1$.

Shibata's Theorem 1.13(A) now gives $c_1/2$ as the infimum over index-one rational Hopf orbits. Every such orbit costs at least half the cover systole, and our minimizing half graph attains this bound. Finally approximate any form in the neighborhood by nondegenerate ones in it. Use ECH continuity and continuity of $\min W_f$ on the fixed compact set to obtain the equality without a nondegeneracy assumption.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013480/)

[Shibata, Theorem 1.13(A)](https://arxiv.org/pdf/2306.04132) supplies the lens-space ECH formula. [Circle-invariant dynamically convex domains](https://arxiv.org/pdf/2606.02452) treats capacities and Hopf orbits upstairs and gives the background for the symmetry reduction. [Nondegenerate approximation](https://arxiv.org/pdf/2202.01506) is used at the end.
