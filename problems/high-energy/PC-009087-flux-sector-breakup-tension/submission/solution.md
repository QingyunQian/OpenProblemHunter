# PC-9087 · A proper-time breakup tension from color-screening hazards and a dynamical polarization calculation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Extracting the Lund breakup tension from a dynamical color flux tube](https://openrsi.foundation/openrsi-physics/commons/p/PC-009087/)

**Full solution**

I define a generator tension from channel-resolved first-screening hazards and solve a longitudinal SU(N) string model with heavy dynamical fundamentals and a slow singlet polarization. The suppression slope is constant for an unpolarizable string. With polarization it follows a Bessel relaxation determined by the field equations. Even after the intact string settles, the tunnelling tension and its relaxed static energy per length can differ. The model predicts their difference and the hierarchy in which the two agree.

This is an analytic controlled-limit calculation for a specified confining gauge theory of the tube. Transverse channels are retained through a uniform-gauge-mode reduction. It supplies an extraction prescription for richer simulations, without claiming numerical values, time dependence in physical four-dimensional QCD or a universal one-parameter Lund law.

## Operational definition

A tension inferred from a breakup law is a slope of a rate. It need not be the expectation value of the gauge-field energy per length. Fix the endpoint preparation, rapidity window, representation of the intact flux, definition of a resolved screening event and the flavor and momentum convention of the generator. Work in the local longitudinal rest frame. Use proper age $\tau=\sqrt{t^2-z^2}$ since string formation and spatial rapidity $\eta$. The invariant string area in a bin is $\tau\,d\tau\,d\eta$.

Prepare an expanding singlet string with dynamical flavors. In the central region use the representation of electric flux through consecutive cuts, obtainable from Casimirs or representation projectors in a lattice Hamiltonian. A first break leaves a segment in the screened sector bounded by two oppositely charged fronts that continue to separate. Require persistence on scales longer than the formation time and shorter than the interbreak time. Tag flavor by conserved flavor currents through the two front world tubes. Tag opposite transverse momentum by the transverse momentum flow there with the intact-string background removed. In a reduction with conserved transverse labels use their flavor-resolved currents directly. The screen and tag can be implemented by gauge-invariant outgoing wave packets. One can measure final records on independent evolutions, reconstructing the vertex from the trajectories of separated fronts. In a dilute decay this avoids repeated projective observations of the unbroken vacuum. The finite formation size sets the vertex resolution.

Divide the number of first breaks in channel $a$ by the ensemble sum of string areas **still intact and at risk** in the bin and by the channel phase-space volume and degeneracy. Denote the resulting intensity by $w_a(\tau)$. Equivalently, for uniform boost-invariant conditions and a first event in a window of width $Y$, survival to age $\tau$ is $\exp[-Y\int^\tau u\sum_a g_a w_a(u)\,du]$ in the local independent nucleation limit, with $g_a$ including bin volumes. In that expression the sum includes open channels even if their tags are not used. Avoid endpoint-contaminated bins and correct migration between tags with an independently calibrated response matrix. A decline of the unconditional vertex histogram alone is not evidence for any change of tension.

Let $u_a=m_a^2+p_{\perp a}^2$ in the generator convention. For $u_b>u_a$ define
$$\kappa_{ab}(\tau)=\frac{\pi(u_b-u_a)}
{\log[(w_a/P_a)/(w_b/P_b)]}.\tag{1}$$
Here $P_a$ is any specified nonexponential channel prefactor apart from the separately removed degeneracy. Use unity for a fit to a pure Lund kernel and report it. Equal slopes from independent masses and transverse bins, including a third tag, test the one-parameter hypothesis. A nonpositive inverse slope or a significant curvature of $\log(w/P)$ rules it out in that bin. If a single number is required even for a curved law, specify the fitted range and weights. For example maximize the conditional multinomial likelihood with probabilities proportional to $g_a P_a e^{-\pi u_a/\kappa}$, fitting the absolute area rate separately. With fixed $P_a$ the fitted mean $u$ equals the sample mean and its derivative with respect to $\pi/\kappa$ is minus the model variance. This identifies the unique interior fit if at least two distinct $u$ occur with positive weight. The generator needs both this conditional law and a total hazard.

## A non-Abelian calculation with a dynamical string

To decide what time dependence and what static comparison to expect, consider the following solvable limit of a confining gauge theory. Use longitudinal $SU(N)$ Yang–Mills with heavy fundamental Dirac fields, coupling $g$ of mass dimension one, and a neutral polarization coordinate $\phi$. The transverse version retains a finite periodic cross section and only the transversely uniform longitudinal gauge connection. The fundamental fields have transverse kinetic momentum $p_\perp=2\pi(n_x,n_y)/L_\perp$ with a specified finite mode cutoff. Equivalently this is a two-dimensional gauge theory with fundamental channels of masses $\sqrt{m_a^2+p_\perp^2}$ and spin multiplicities. The equivalence follows by diagonalizing the transverse Dirac mass matrix, whose square is $m_a^2+p_\perp^2$ in Hamiltonian form. The gauge group acts identically on the channels, and a created hole has total transverse momentum zero. This explicit reduction tests the transverse mass rule in that model. It does not include scattering on transverse gluons.

Use gauge kinetic term $-K(\phi)F^a_{\mu\nu}F^{a\mu\nu}/4$ with $g$ in the covariant derivative, and scalar term $F_s^2[(\partial\phi)^2-\mu_s^2\phi^2]/2$. Set $1/K=1+\epsilon\phi$ near the sampled range with positive smooth continuation elsewhere. In two dimensions Gauss' law between charges fixes the displacement representation. The electric Hamiltonian is displacement squared divided by $2K$, so the excess energy per length over zero flux, at identical polarization, is
$$w(\phi)=\frac{g^2C_F}{2K(\phi)}=\sigma_0(1+\epsilon\phi),\qquad C_F=\frac{N^2-1}{2N}.$$
The fields in this formula are renormalized low-energy parameters with heavy virtual effects absorbed to the working order. A pair can replace the fundamental flux by singlet flux. An adjoint interior costs more energy and has no expanding thin-wall saddle. The force for the screening channel is the difference of the two flux-sector Hamiltonians. Using a bare external field times the test charge would discard the change of field caused by the pair.

Create two ultrarelativistic conjugate sources at the origin, moving on the two outgoing null rays in the ideal limit. The initial scalar is in its unsourced vacuum. Between the rays and before breaking, the retarded boost-invariant classical solution obeys
$$\phi''+\phi'/\tau+\mu_s^2\phi=-\sigma_0\epsilon/F_s^2,\quad
\phi(0)=\phi'(0)=0.$$
The radial damping term comes from the longitudinal d'Alembertian. Regularity at the light cone excludes the singular Bessel solution. Put $\delta=\sigma_0\epsilon^2/(F_s^2\mu_s^2)$ with $0<\delta<1/4$. Then
$$\epsilon\phi(\tau)=-\delta[1-J_0(\mu_s\tau)],\qquad
w(\tau)=\sigma_0[1-\delta+\delta J_0(\mu_s\tau)].\tag{2}$$
For example one may continue $1/K$ smoothly above its linear extrapolation when $\epsilon\phi<-1/2$ to keep it positive. The entire trajectory and the equilibrium minimum remain in the linear range. This construction generates the time dependence from the initial string and its back-reaction on a slow degree of freedom with constant Lagrangian parameters.

## What (1) measures

Take $m_{\perp a}^2\gg\sigma_0$ for a fixed set of channels with distinct squared masses separated by order their squared masses. Put $\rho_a=m_{\perp a}/w(\tau)$. Measure away from the fronts, with $\rho_a\ll\tau$, $\mu_s\rho_a\ll1$, large $F_s$ and negligible probability of a second break on the formation scale. This hierarchy is possible by decreasing $\mu_s$ and increasing $F_s$ at fixed $\delta$. Use a large but finite string and endpoint energies sufficient for the chosen ages. In a locally uniform patch the Euclidean action cost of a disk screened by a fundamental worldline is
$$\mathcal B(\rho)=2\pi\rho\,m_{\perp a}-\pi\rho^2 w(\tau).$$
This follows directly by replacing the displacement sector inside the loop. The mass is the wall mass after short-distance self energy is matched, common to the static and dynamical calculation. At fixed enclosed area the circle minimizes perimeter. Variation of the radius gives one negative direction at $\rho_a$ and action $\pi m_{\perp a}^2/w$. Thus to leading exponential order
$$\log w_a=\log P_a-\pi u_a/w(\tau)+o(u_a/\sigma_0),$$
where the small error denotes a relative action error tending to zero in the stated joint hierarchy. Smooth background variation across the saddle is small in $\mu_s\rho_a$ and $\rho_a/\tau$. The polarization induced by the disk itself is also small. The two-dimensional massive Green function grows only logarithmically at small separation. Integrating its response to the removed source over the disk gives $|\epsilon\Delta\phi|=O(\delta(\mu_s\rho_a)^2[1+|\log(\mu_s\rho_a)|])$. Scalar fluctuations are suppressed at large stiffness, and determinant powers or fixed color factors are subleading to the large action. The dilute vacuum bounce gives the real-time decay hazard through false-vacuum survival, counted once per screened disk. In this regime outgoing walls follow the continuation $z^2-t^2=\rho_a^2$ locally about the centre. The vertex tag and the disk centre consequently agree to formation-scale resolution.

It follows that
$$\kappa_{ab}(\tau)=\sigma_0[1-\delta+\delta J_0(\mu_s\tau)]+o(\sigma_0).$$
The constant-string control $\epsilon=0$ gives $\sigma_0$ independent of age. For nonzero $\delta$ the first correction at $\mu_s\tau\ll1$ is $-\sigma_0\delta(\mu_s\tau)^2/4$ and later the deviation from the limiting value oscillates with a decaying envelope. One can compare times separated by order $1/\mu_s$ while keeping the relative action error much smaller than fixed $\delta$. This is a dynamical counterexample to mandatory time independence. Rare channels may require large statistics.

## Static comparison

At equilibrium the zero-flux minimum is $\phi=0$. The intact branch minimizes $F_s^2\mu_s^2\phi^2/2+\sigma_0(1+\epsilon\phi)$, giving $\epsilon\phi_*=-\delta$. Its static excess per length is
$$\sigma_{\rm stat}=\sigma_0(1-\delta/2),\qquad
\kappa_{\rm late}=\sigma_0(1-\delta),\qquad
\sigma_{\rm stat}-\kappa_{\rm late}=\sigma_0\delta/2$$
to the stated orders. For the static test use the slope of the constrained unscreened branch at lengths much larger than the scalar relaxation length, or first decouple real heavy-pair production when measuring that branch. With dynamical screening the true ground-state static potential flattens asymptotically. It would be incorrect to use that zero slope as the tunnelling tension. In fact in the fast-bounce hierarchy there need not be a ground-state linear window long enough to relax the scalar.

The difference is the stored scalar energy left behind when the flux disappears faster than the polarization can change. If both phases instead equilibrate across a disk much larger than the polarization length, the bulk work is the equilibrium energy difference. The finite interface layer then belongs to the wall mass and perimeter corrections. With those masses consistently rematched the thin-wall area coefficient is $\sigma_{\rm stat}$. Equality also holds directly in the unpolarizable control. Thus a generator can distinguish a local suppression scale from a static slope without assuming a phenomenological time law. The calculation fixes both in a specified dynamical model. Applying (1) to four-dimensional QCD requires the corresponding measured channels and checks of the single-slope hypothesis.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009087/)

- [PC-009087, official shard 454](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/454.json), [metadata correction #6703](https://github.com/OpenRSI-Foundation/physics-commons/issues/6703) and [hadronization white paper](https://arxiv.org/abs/2611.00214).
- [Hunt-Smith and Skands, String Fragmentation with a Time-Dependent Tension](https://arxiv.org/abs/2005.06219) for the phenomenological time-dependence question.
- [Electric Flux as a Criterion for String Breaking and Schwinger Pair Production](https://arxiv.org/abs/2610.24175) for the distinction between flux-resolved sectors and an equilibrium energy crossing.

## Prior work on this problem

The matching issue #6703 concerns bibliographic metadata. A time-varying tension had been postulated phenomenologically and flux screening is an established diagnostic. This answer derives a time profile from a gauge-sector work difference, gives a measurement protocol and compares it to separately equilibrated static branches.
