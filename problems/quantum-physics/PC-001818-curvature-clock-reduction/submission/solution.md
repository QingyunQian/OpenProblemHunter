# PC-1818 · Geometrically timed Gaussian reduction of a standard scalar with causal record access and bounded mean stress production

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Existence or strengthened no-go theorem for standard-field relativistic collapse models with state-dependent operators in curved spacetimes](https://openrsi.foundation/openrsi-physics/commons/p/PC-001818/)

**Full solution**

The existence alternative holds on expanding compact flat-slice spacetimes with scale factor proportional to proper time. I give a covariant Poisson reduction law for one scalar, delayed access to marks, a no-signaling proof through intervening hits and a uniform mean local stress-change bound $\lambda\|f\|_2^2(t-t_0)/(8\sigma^2)$ for quasifree Hadamard inputs. Selective hits distinguish separated classical field profiles.

Covariance is under isometries of the specified backgrounds. The selective state uses a foliation fixed by scalar curvature. Observers have no access to a mark before the common future of the probe, and there is no vacuum stability assumption. Stress is controlled in mean for the stated input class. This construction does not apply in flat or de Sitter spacetime.

## Scope

The existence alternative has an example on a curved class with a geometrically determined clock. Use a standard massive scalar and classical random collapse events. There is no mediating quantum field. The probes are linear field smearings on a curvature leaf. Any classical access to the result starts in the common future of the **whole** smearing. This last rule matters even when ordinary field measurements alone are causal.

The question [1] permits a specified curved class. Neither a flat-space extension with stable vacuum [2] nor de Sitter invariance [3] is imposed. Covariant reduction operators and their Hadamard analysis have precedents [4]. Causality of Gaussian field updates is known [5]. The contribution is a geometry-only choice of clock and support, a multi-event law including record accessibility, an explicit uniform local stress estimate and selective localization in the same dynamics.

## Dynamics

Use globally hyperbolic spacetimes isometric to
$$
 (0,\infty)\times\mathbb T^3,\qquad ds^2=-dt^2+t^2 d\mathbf x^2
$$
with a flat unit torus and future expansion. The scalar curvature $R=6/t^2$ fixes $t=\sqrt{6/R}$. Its levels are compact Cauchy surfaces. No chosen coordinates or extra timelike vector enter the law. The same construction works on other flat tori subject to a minimum injectivity radius. Covariance means equivariance under time-oriented isometries and arbitrary coordinate presentations, including transport of initial data. The selective state has a physical preferred foliation determined by the metric.

Use units $\hbar=c=1$. Initialize at $t_0>0$ a minimally coupled Klein–Gordon field of mass $m>0$ in the free interaction picture. Take regular states in a Hadamard representation, in particular quasifree Hadamard states with smooth means. Draw an independent Poisson process of intensity $\lambda\,d{\rm vol}_g$, $\lambda>0$. There are a.s. finitely many hits in bounded future slabs and no tied times. At $(s,x)$ use a real smooth radial bump $f_{s,x}$ on that leaf with fixed physical shape and nonzero integral in a ball of physical radius $r<t_0/2$. Let
$$
 Q=\int_{\Sigma_s} f_{s,x}(y)\phi(s,y)\,d\Sigma_s(y),\qquad
 M_z=(2\pi\sigma^2)^{-1/4}\exp[-(Q-z)^2/(4\sigma^2)]
$$
for resolution $\sigma>0$. This uses a standard canonical field smeared in Cauchy data. Sample $z$ with density $\omega(M_z^2)$, replacing $\omega(A)$ by $\omega(M_z A M_z)/\omega(M_z^2)$. The spectral theorem gives normalization and permits iteration. Hits occur independently of observers. The allowed state dependence can be written explicitly by sampling the innovation $u=z-\omega(Q)$ with operator $M_{u+\omega(Q)}$ when the mean exists. This centering is just a relabeling. Only the original mark $z$, never the state-dependent innovation or a conditional mean, can be released. The model needs no intrinsically nonlinear average channel.

If marks themselves are observable, release the result on the normal worldline of the center at $t=s\exp(2r/s)$, with access subsequently only in its causal future. Light covers comoving distance $\log(t/s)$ whereas every point in the probe is within $r/s$. This accessibility rule is part of the model. Conditional state functionals cannot themselves be read out. One can also leave all marks hidden and make ordinary field tests only.

## Causality with intervening hits

Integrating an unread mark gives
$$
 {\cal C}^*(A)=\int e^{iuQ} A e^{-iuQ}\,d\nu(u),
 \qquad \nu={\cal N}(0,1/(4\sigma^2)).
$$
In spectral variables $q,q'$ both sides multiply kernels by $\exp[-(q-q')^2/(8\sigma^2)]$. Each conjugation multiplies a Weyl operator by a scalar phase by the canonical commutation relations. It therefore preserves **every** local von Neumann algebra of the free field even if the support of $Q$ straddles the boundary. This rules out a shortcut through a partially overlapping unread hit.

Take finite sequences of local agent interventions and tests. Allow arbitrary normal instruments given by local Kraus families on bounded leaf patches with normalized total operations, and causal communication of recorded outcomes. A choice or readout on a whole patch counts its full support. Spatially extended apparatuses between a source and a target must themselves propagate causally, for example by successive local couplings with local memories. No simultaneous operation transporting information across separated sites is allowed as an intermediary.

Condition on the independent hit locations. To predict any terminal records work backwards through their past cone. Between events the free field has finite propagation. A retained collapse result has the entire original smearing in the past cone by the release rule, so its two Kraus factors keep the effect there. Unread results outside that past are integrated out by the algebra-preserving map above even if some of their probes meet the cone. Operations performed before release cannot condition on that mark. An arbitrary action spacelike to the effect drops out after summing its outcomes, since its local Kraus operators commute with the effect and $\sum_l K_l^\dagger K_l=I$. With ordinary apparatus steps, include the histories of all classical controls of the tested records and their own causal ancestors. Each relevant input of an intermediate apparatus must be in the causal past of its output or the apparatus must be resolved into its causally propagating steps. Summing irrelevant histories gives the same backward induction. Equivalently for bare field interventions separated by any number of unread hits, the effect never leaves the freely propagated past algebra. This proves operational no-signaling after averaging the locations as well. Merely showing commutation of disjoint hits would not suffice.

## Stress production

Use the same local Hadamard subtraction and finite curvature counterterms for every comparison. Starting in a quasifree Hadamard state with smooth mean, on each free segment the selected state still has Hadamard two-point function. To check this, Fourier-expand each Gaussian $M_z$ in $e^{iuQ}$ with Gaussian-integrable weight. Combine the Weyl factors around a Weyl test using the scalar commutators. In the initial Gaussian characteristic function the original quadratic test covariance factors out. Remaining test dependence is through smooth means and finitely many linear pairings with the $Q$'s, either commutators or symmetric covariances. These pairings are smooth solutions in the test variable. Indeed the Hadamard two-point distribution can be restricted in one variable to a spacelike leaf and integrated there against a smooth bump. No nonzero null covector can be conormal to that leaf. Two derivatives at zero under the auxiliary integral are justified by Gaussian decay with polynomial prefactors. Thus the difference from the initial freely extended two-point function is smooth, including one-sided limits at a jump. The argument also applies to finite superpositions of smooth coherent shifts, by inserting their Weyl factors.

For a mean production criterion use the nonselective maps, equivalently independent momentum kicks $u$ with variance $1/(4\sigma^2)$. Let $F_{s,x}$ solve the classical free equation after the hit with data $(0,f_{s,x})$ at $s$. The field shifts by $\pm u F_{s,x}$ and cross terms vanish by centering and independence. Using the quadratic minimally coupled stress tensor and Poisson integration gives
$$
 \mathbb E\langle T_{\mu\nu}(t,y)\rangle_{\rm ren}
 -\langle T_{\mu\nu}(t,y)\rangle_{\rm free,ren}
 =
 \frac{\lambda}{4\sigma^2}\int_{t_0}^t ds\int_{\Sigma_s}
 T^{\rm cl}_{\mu\nu}[F_{s,x}](t,y)\,d\Sigma_s(x).
$$
This averaging can first be performed on the point-split two-point functions. For fixed hit locations the averaged Gaussian update is a classical finite-rank covariance addition. Its mean and second moments follow also by differentiating the product of Weyl characteristic functions. For quasifree initial data the conditional covariance is independent of the marks and the conditional mean is affine Gaussian, by the same Gaussian integration. Hence the local subtracted expectations are integrable for fixed hit locations. In taking the Poisson average on a finite slab the added covariance and its differentiated diagonal have bounds linear in the hit count by uniform smoothness of the impulse solutions. More explicitly, for the mean-stress criterion restrict to quasifree initial data. For symmetrically ordered linear tests the finite joint Gaussian calculation is classical regression with an independent readout noise of variance $\sigma^2$ and an independent momentum kick at each step. Indeed multiplication by $M_z$ on both sides gives a kernel factor proportional to
$
\exp[-((q+q')/2-z)^2/(2\sigma^2)]\exp[-(q-q')^2/(8\sigma^2)] .
$
The first is a likelihood on the midpoint and the second convolves the conjugate momentum by the kick law under Fourier transformation of the difference. This Wigner calculation only uses finitely many smearings at once, which may be completed to a finite symplectic subspace. The mark covariance $V$ is at least $\sigma^2 I$ because the readout noise never enters the free evolution. For $n$ hits the cross-covariance vector $C$ of a later field with the marks has smooth entries bounded together with first derivatives by $O(1+n)$ on a compact slab, from the initial smeared two-point function plus at most $n$ smooth impulses. The subtracted covariance correction from conditioning is $-C^t V^{-1} C$ in kernel notation. Its differentiated diagonal and the second moments of the conditional mean fluctuation are therefore $O(n(1+n)^2)$. Poisson moments suffice. This proves integrability for the stated class.

In a comoving orthonormal frame the absolute value of each classical component is bounded by energy density. For $E_F(t)=\frac12\int_{\Sigma_t}(\dot F^2+|\nabla_\Sigma F|^2+m^2F^2)d\Sigma_t$ the field equation and integration by parts give $\dot E_F\le3 E_F/t$. Thus $E_F(t)\le(t/s)^3\|f\|_2^2/2$, with the initial physical norm fixed. By homogeneity the integral of energy density over centers at fixed $y$ is $(s/t)^3 E_F(t)$. Every component of the mean change is therefore bounded by
$$
 \frac{\lambda\|f\|_2^2}{8\sigma^2}(t-t_0).
$$
Integrate against the sum of the absolute test components for smooth compact stress smearings. Stress here is the segmentwise expectation of the usual operator. There is no claim of conservation at jumps, a deterministic bound on rare marks, or coupled semiclassical gravity.

## Selective localization

At a hit the joint spectral statistics of $Q$ and the mark agree with sampling $q$ from the input spectral law and adding independent Gaussian noise of variance $\sigma^2$. The mean posterior variance is at most $\sigma^2$ by using the mark itself as estimator. Take two smooth coherent shifts with means $\pm D$ of $Q$ and fixed variance $v$, in a normalized superposition in a pure quasifree Hadamard representation. The probability of a wrong sign mark on either branch is at most $\exp[-D^2/(2(v+\sigma^2))]$. For each sign the integrated squared norm of the unwanted vector after applying $M_z$ equals this wrong-sign probability times its coefficient squared before common normalization. Cauchy–Schwarz bounds cross terms by its square root times the surviving norm. The initial overlap tends to zero by the same two-bin estimate. Thus sign probabilities tend to branch weights. The normalized selected ray approaches the corresponding filtered branch in probability because the expected squared unwanted fraction is bounded by the integrated unwanted squared norm.

Smooth profiles differing in the locations of two macroscopic field lumps can be chosen so that a positive spacetime volume of smears discriminates the branches just after preparation, by continuity. There is positive probability for the first hit to occur there. This is localization of field configurations, with no assertion about arbitrary particle-number eigenstates. Its cost is a physical geometric clock, delayed access to marks and finite spatial resolution.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001818/)

[1] Muciño et al., [Demystifying Relativistic Quantum Collapse](https://arxiv.org/abs/2608.26474).

[2] Myrvold, [Relativistically Invariant Markovian Dynamical Collapse Theories Must Employ Nonstandard Degrees of Freedom](https://arxiv.org/abs/1709.03219).

[3] Titov, [de Sitter no-go result](https://github.com/OpenRSI-Foundation/physics-commons/issues/342).

[4] Juárez-Aubry, Kay and Sudarsky, [Generally covariant dynamical reduction models and the Hadamard condition](https://arxiv.org/abs/1708.09371).

[5] Jubb, [Causal State Updates in Real Scalar Quantum Field Theory](https://arxiv.org/abs/2106.09027).

## Prior work on this problem

Titov [#342](https://github.com/OpenRSI-Foundation/physics-commons/issues/342) gives a de Sitter obstruction. My result addresses the still-open construction alternative in a class with a geometric clock. Gaussian reduction and Hadamard arguments [4] and causal Gaussian updates [5] are prior ingredients. I add the metric support and release rules, composition check and a uniform stress bound for iterated Poisson reductions.
