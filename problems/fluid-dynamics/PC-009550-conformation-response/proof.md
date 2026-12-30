# An existence and localization test by eliminating polymer conformation

**Partial result.** The finite-time contraction test eliminates the conformation tensor for trial velocities. The residual, trace compatibility and zero-infimum formulation still require a nonlinear wave search. Checking decay of the reduced solution likewise presupposes a family of waves. Only the separate small-deformation exclusion gives a direct test on the base in its nondiffusive, zero-inertia linear sPTT regime. General onset and localization from the base data remain open.

## 1. Class and observables

Take streamwise-periodic boxes with smooth cross section, including a pipe, a channel with a periodic span, or a periodic body-forced box. Use no slip on physical walls and fix any free mean or flux. Write $U,C_0$ for the specified rectilinear base state, $u$ for total velocity, $c$ for speed, $w=u-ce_x$, $A=\nabla u$ with $A_{ij}=\partial_j u_i$, and $C$ for positive definite conformation. Use
$$
 w\cdot\nabla C=AC+CA^t-a(s)C+b(s)I+\kappa\Delta C,\qquad s=\operatorname{tr}C .
$$
Here $\kappa\ge0$ and the optional diffusion has homogeneous Neumann boundary conditions. Write the polymer stress as $(1-\beta)T(C)/Wi$ with solvent fraction $0<\beta<1$. Representative conventions are

| Law | $Wi\,a$ | $Wi\,b$ | $T$ |
|---|---:|---:|---|
| Oldroyd-B | $1$ | $1$ | $C-I$ |
| FENE-P | $f=(L^2-d)/(L^2-s)$ | $1$ | $fC-I$ |
| linear simplified PTT | $f=1+\epsilon(s-d)$ | $f$ | $C-I$ |

Take $L^2>d$ and restrict to admissible trace ranges with positive coefficients. Use the actual units and stress law of a given model. The response argument extends to other positive scalar relaxation and source functions. If their values depend on extra scalar invariants, include those scalar fields and their consistency tests below.

Consider regular waves, for example $C^{1,\alpha}$ velocity and tensor for some $\alpha>0$, satisfying the equations weakly, with a classical transport derivative or the corresponding Neumann diffusion equation. Smooth waves are included. A centre wave must have streamwise variation and an extension sheet around the chosen zero-base-shear symmetry locus. Because the question specifies no numerical contrast or width, one can fix any closed observational test with a positive contrast. For example require a positive lower bound on streamwise variation, the imposed reflection or axial symmetries, and an extension ridge of prescribed minimum contrast over flanking samples within a narrow tube of the locus. A curved arch may use a compact family of trial ridges with the same bounds. Evaluate these tests on the reconstructed fields. Unspecified positive margins can be exhausted by rational thresholds. The criterion below works for each such test and does not require a stagnation point or linear instability.

## 2. Elimination by a positive linear evolution

For a trial solenoidal $u$ obeying the walls and constraints, a trial $c$, and a scalar field $s$ (unneeded for Oldroyd-B), construct the **homogeneous** tensor evolution $G(t)$ with generator
$$
 \mathcal L X=\kappa\Delta X-w\cdot\nabla X+AX+XA^t-a(s)X .
$$
Use the uniform matrix operator norm. The following three conditions together are necessary and sufficient in terms of unknown wave fields. They re-express the wave equations.

1. At some finite $T>0$, $\|G(T)I\|_\infty<1$.
2. Form
$$
 Z=(I_{\rm op}-G(T))^{-1}\int_0^T G(t)[b(s)I]\,dt . \tag{1}
$$
Check admissibility, regularity and the chosen centre morphology on $u,Z$. Require $\operatorname{tr}Z=s$ if a trace field was used.
3. With $v=u-U$, for all solenoidal test velocities $h$ satisfying the homogeneous constraints, require
$$
 \beta\int\nabla v:\nabla h+
 \frac{1-\beta}{Wi}\int[T(Z)-T(C_0)]:\nabla h+
 Re\int(w\cdot\nabla u)\cdot h=0. \tag{2}
$$
This subtracts the same applied forcing, and $U$ has zero convective derivative. For fixed flux use zero-flux tests so a pressure-gradient adjustment is allowed. With fixed pressure gradient the flux is free. The stress can alternatively be put through the linear Stokes inverse at $Re=0$, using the actual cross section.

**Proof.** $G$ preserves the positive cone. Without diffusion this follows from congruence along characteristics. With diffusion one may use the parabolic minimum principle on $e^tXe$ for a fixed unit vector $e$ in a first null direction. The stretching and relaxation terms vanish in that direction at contact, and Neumann data preserve the scalar minimum principle. Adding a small strictly positive supersolution perturbation and then taking its size to zero gives the non-strict result. Positivity and $-I\le X\le I$ show that the operator norm is exactly $\|G(t)I\|_\infty$.

If a genuine wave exists, $mI\le C\le MI$ on the finite box, and $\mathcal L C=-bI\le-\delta C$ for $\delta=\min b/M>0$. Comparison gives
$$
 G(t)I\le m^{-1}G(t)C\le(M/m)e^{-\delta t}I .
$$
This proves condition 1, even with strong transient stretching. Conversely condition 1 gives exponential stability by the semigroup property. The inverse in (1) is a norm-convergent geometric series. Thus $Z=\int_0^\infty G(t)[bI]\,dt$ is the unique steady response, positive definite because the short-time source is uniformly positive. The trace check recovers the actual nonlinear constitutive equation. Equation (2) supplies momentum balance by the solenoidal projection, with pressure reconstructed as a Lagrange multiplier. This proves both directions. A bound on the omitted history after $j$ periods is $\|G(T)I\|_\infty^j$ times the norm of the one-period integral divided by $1-\|G(T)I\|_\infty$.

For $\kappa=0$ the entire test (1) uses only finite path histories and a converging series. On trajectories of $w$ let $F$ solve $\dot F=AF$ from identity. Propagating for time $t$ to a specified endpoint gives $G(t)X=e^{-\int a}F X_{\rm start} F^t$. Thus condition 1 is a bound on **maximal** weighted deformation over the domain. At an Oldroyd-B stagnation point a necessary consequence is $2\max\operatorname{Re}\operatorname{eig}(A)<1/Wi$. A periodic streamline gives the corresponding strict Floquet bound. Point tests alone omit transient or nonperiodic histories and the momentum feedback in (2).

### A test without an unknown tensor or an assumed solution branch

For clarity, the criterion has an equivalent sequence of compact trials. On a fixed box take bounded $C^{1,\alpha}$ balls of admissible velocity and trace fields, bounded speeds, trace intervals separated from singularities and a prescribed bound on the reconstructed $C^{1,\alpha}$ norm. Exhaust bounds by integers and $\alpha>0$ by reciprocals of integers. For each choice fix an integer $T$ and keep trials with $\|G(T)I\|_\infty\le 1/2$. Check whether the infimum of the following nonnegative sum is zero, assigning infinity to an empty set.

* Use the uniform trace defect and the dual norm of (2) on unit $H^1$ tests.
* Add distance in the uniform topology to the compact admissible tensor ball, including positive eigenvalue margins and any specified closed morphology conditions on the pair. For derivative observables use a compact joint ball and distance to that ball in the weaker topology. Impose the same margins on the limiting pair.

The search is over functions and is not a base-only criterion. A zero infimum for **one fixed choice of bounds** suffices. Indeed the trials are compact in $C^1$ after passage to subsequences. Finite-time evolutions on $I$ and the scalar source depend continuously in uniform norm on these coefficients. For transport this is continuous dependence of the flow and deformation. With fixed positive diffusion it follows by the linear parabolic equation for differences, using bounded coefficients and the bounded finite-time spatial gradients of the limiting evolution on these regular data. The geometric tail is uniformly small on the retained trials. Hence (1), the trace and the stress integrals converge, and compact distance zero gives the required regularity and positive margins. Conversely every regular wave fits some bounds and admits a strict contraction below $1/2$ at sufficiently large integer time. This also permits progressively finer finite nets with vanishing tolerances. Allowing arbitrarily rough trials while taking residuals to zero would not justify existence.

## 3. An explicit exclusion from the base and material alone

There is a stronger shortcut for nondiffusive zero-inertia linear simplified PTT with $0<\epsilon\le1/d$. Let $B=C_0$, $J=B^{-1}$, and let $C_P$ be a velocity Poincaré constant under the imposed constraints. Use uniform operator norms except where Frobenius norm is indicated. Define
$$
 m_*=\epsilon\left(\|B\|_\infty^{-2}-
 \sqrt d\,\|J(I-B)J\|_{\infty,F}\right),\quad
 h_*=2\|J-I\|_\infty+
 C_P\|J\|_\infty^2\|\nabla B\|_{\infty,F}.
$$
Then **no nontrivial regular wave of any amplitude exists** if
$$
 m_*>0,\qquad h_*^2<8\beta m_* /(1-\beta). \tag{3}
$$
This shows explicitly how geometry, shear-dependent base conformation, viscosity ratio and relaxation nonlinearity enter. $Wi$ enters through $B$. Failure of (3) is inconclusive.

To verify, write $D=C-B$, $f=1+\epsilon(\operatorname{tr}C-d)$ and $f_0$ analogously. Integrate the material derivative of $\operatorname{tr}(JC)-\log\det(JC)-d$, which is zero by incompressibility and tangency. The base derivatives use $w\cdot\nabla B=(\nabla U)B+B(\nabla U)^t+f_0(I-B)/Wi+v\cdot\nabla B$. Cancellation of all common stretching terms leaves the integral of
$$
 2\operatorname{tr}(DJ\nabla v)-\operatorname{tr}(JDJ\,v\cdot\nabla B)
 +\frac{-f\operatorname{tr}(JDC^{-1}DJ)
 +(f-f_0)\operatorname{tr}(JDJ(I-B))}{Wi}.
$$
Here $f\ge\epsilon\operatorname{tr}C$, so the last numerator is at most $-m_*|D|_F^2$, using Cauchy–Schwarz and $\operatorname{tr}(JDC^{-1}DJ)=|C^{-1/2}DJ|_F^2$. Split $J=I+(J-I)$ in the stretching term. Equation (2) tested with $v$ turns its identity part into $-2Wi\beta\|\nabla v\|_2^2/(1-\beta)$. Consequently
$$
 0\le-\frac{m_*}{Wi}\|D\|_2^2-
 \frac{2Wi\beta}{1-\beta}\|\nabla v\|_2^2
 +h_*\|D\|_2\|\nabla v\|_2 ,
$$
which forces the base state under (3). This shortcut does not extend by setting $\epsilon=0$. With an independent bound $\|C\|_\infty\le M$ in Oldroyd-B one can use $m_*=(M\|B\|_\infty^2)^{-1}$ instead. The verifier checks the identity, shear histories and illustrative homogeneous-shear margins.

## 4. Localization on growing boxes

Use the same base and translate the nonvanishing core to the origin. Say a family localizes in chosen growing coordinates if its perturbations go uniformly to zero away from a bounded core in those coordinates as the core radius tends to infinity, using periodic distances. For uniform regular families with bounded speeds and positive margins, it is necessary and sufficient to impose this tail test only on $v$ and the independent scalar $s-\operatorname{tr}C_0$ in the reduced trials. **For Oldroyd-B the velocity alone suffices.** Require a uniform local $C^{1,\alpha}$ bound and uniform upper and lower conformation bounds. These conditions exclude escaping singular layers.

Indeed if the conformation tail did not vanish, translate offending points to the origin along a sequence of ever larger boxes. Compactness gives a local limit solving the equations on the limiting cylinder, also up to any unchanged cross-sectional walls. The tail tests give the base velocity and base coefficients there. The bounded limiting tensor and the base solve the same linear forced equation. Their difference is propagated by the homogeneous evolution, which decays uniformly by comparison with the bounded positive base as in Section 2. The comparison holds on the infinite cylinder for bounded solutions by characteristics or the bounded parabolic maximum principle (one may add a vanishing positive quadratic spatial barrier times an exponential in time). The difference is therefore zero, contradicting the chosen points. The converse is immediate, and stress localization follows by continuity. The argument applies independently in streamwise and spanwise directions.

To ask for the existence of such a family, apply the compact test on arbitrarily large boxes with common regularity and core margins, and for each integer $j$ impose a common radius $R_j$ beyond which the reduced perturbation is at most $1/j$. The same compactness gives a nontrivial localized limit. If the question is about a particular continued family, use its trials and the same tail test. Simply finding waves on every large box would also allow periodic repetition. These criteria distinguish that case without assuming that linear instability, finite extensibility or two stagnation points are universal prerequisites.
