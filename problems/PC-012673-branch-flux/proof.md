# A normalized branch measure and an inhomogeneous no-boundary example

**Partial result.** For nonzero harmonics of a minimally coupled free scalar on a fixed expanding de Sitter branch, the Euclidean regular mode gives a moving Gaussian current and a finite conditional flux independent of the transverse graph. Every fixed harmonic becomes phase dominated at late time. The homogeneous mode is excluded and the outgoing branch weight is an input.

The probability normalization here is conditional on selecting one outgoing branch with a finite nonzero background flux. The convention of assigning that flux value one is not a saddle-point calculation. There is no absolute scale of a homogeneous Wheeler–DeWitt solution fixed by current conservation alone. Here is a criterion, a prescription and a non-minisuperspace realization at semiclassical order.

## Prescription

First fix topology, integration cycle, residual gauge quotient, ordering, and the renormalized relative saddle coefficients. Retain a decoherent outgoing component without superposing its time reverse. At finite mode cutoff let $q^A$ be physical configuration coordinates with density $m(q)$ in the kinetic ordering $m^{-1}\partial_A m G^{AB}\partial_B$ (derivatives act on everything to their right). With real potential and the same self-adjoint boundary conditions for both factors the conserved vector density is
$$j^A=\hbar m G^{AB}\operatorname{Im}(\Psi^*\partial_B\Psi).$$
This follows by subtracting the conjugate equation. To transport order it is $m|A|^2 G^{AB}\partial_B S$. Use the corresponding perturbation current too if the conditional wave has a phase. Gauge-fixing determinants belong in the reduced density once, not again on every section.

Require a measurable congruence of current lines, unique off a flux-null set, and sections meeting almost every line once transversely with the positive orientation. For a set $E$ of lines use
$$\nu(E)=\int \mathbf1_E\,\delta(F(q))\,j^A\partial_A F\,d^n q$$
for section $F=0$. The Jacobian cancels monotone reparametrizations of $F$. Straighten the flow locally: in coordinates $(s,\xi)$ of flow time and label, $j^\xi=0$ and $\partial_s j^s=0$. Every graph $s=s(\xi)$ therefore gives the same density $j^s d\xi$, even for noncompact sections by positive exhaustion in label space. This requires no injection or loss of lines at boundaries. Normalize by $0<\nu(\mathrm{all})<\infty$, or multiply the branch wave by its inverse square root. The induced prescription is unique among probabilities proportional to flux. Nodes, recrossings, leaks or infinite total measure cannot in general be repaired by taking an absolute value or a section-dependent cutoff.

For infinitely many modes one must supply a countably additive limit. A sufficient test is convergence of finite-label marginal laws to consistent probabilities on standard Borel coordinates, mass tightness in the intended field space, and a limiting measurable flow carrying the labels to the sections. Kolmogorov extension then determines the law. If comparing distinct sectors, normalization of each separately would erase their weights: a common regulator and finite relative total fluxes must also be supplied.

## Explicit inhomogeneous realization

Use the expanding closed de Sitter WKB branch away from the turning point with a free conformally coupled massless spectator in the regular Euclidean state. Work to Born–Oppenheimer transport order, retaining all spectator harmonics and neglecting their backreaction beyond renormalized background terms. Use conformal time and the rescaled field $a\phi$, with the canonical boundary phase removed by the associated momentum shift. On the unit three-sphere harmonic index $n=1,2,\ldots$ has multiplicity $n^2$ and frequency $n$ since the spatial eigenvalue is $n^2-1$ and conformal curvature adds one. In Euclidean conformal time the regular cap reaches $-\infty$. The regular classical oscillator ending at $q$ is $q e^{n(\eta-\eta_f)}$; its on-shell quadratic action is $n q^2/2$. Thus the normalized squared conditional amplitude is the product of
$$\sqrt{n/(\pi\hbar)}\exp(-n q_{ni}^2/\hbar)\,dq_{ni}.$$
The Lorentzian oscillator ground states only acquire a common phase. Choose background outgoing WKB prefactor so its reduced current through a constant-radius section equals one, i.e. modulus squared inverse to $m(a)|G^{aa}\partial_a S_0|$ in separated canonical variables. The conditional zero point phase is included in the background phase convention with vacuum terms renormalized at that order. The reduced transport equation is $\partial_\eta|\chi|^2+\sum\partial_q(\hbar\,\mathrm{Im}\chi^*\partial_q\chi)=0$. Here all label velocities are zero in rescaled variables. The total section flux is exactly the displayed product probability at every cutoff and on every transverse graph in this regime. Rotational redundancy can be removed by pushing this invariant law to its orbit quotient, which keeps mass one.

All marginal laws are already consistent. The expected squared Sobolev norm of order $-s$ is proportional to $\sum_n n(1+n^2)^{-s}$, finite for $s>1$. The same estimate with $1<s'<s$ and compact embedding gives tightness in order $-s$. The limiting field is distribution-valued, with physical field along a line obtained by division by $a$. This realizes positive normalized history flux with infinitely many inhomogeneous labels, without invoking a flat functional volume.

Nothing here fixes weights across unprescribed topologies or cycles. A decoupled noncompact label with constant positive weight, for example, already makes the total flux divergent; no normalized measure proportional to it exists. The criterion distinguishes that issue from section independence.

## Moving modes on the same background

The real conformal ground state above gives a conditional quantum distribution, with no oscillatory dependence on those labels. For a distinct test choose a free **minimally** coupled massless spectator and retain only inhomogeneous harmonics $n\ge2$ on the unit three-sphere. The spatially constant mode cannot be assigned the Gaussian below. Its treatment is a separate physical input, as emphasized by [Kirsten and Garriga](https://arxiv.org/abs/gr-qc/9305013) and [Tolley and Turok](https://arxiv.org/abs/hep-th/0108119). Use the unscaled field coordinate $q$, $a=1/(H\cos\eta)$, $0<\eta<\pi/2$ and conformal action $\frac12\int a^2[(q')^2-(n^2-1)q^2]d\eta$.

The regular saddle solution, up to normalization, is
$$
 f_n=(n\cos\eta-i\sin\eta)e^{in\eta},\quad
 f_n'=i(n^2-1)\cos\eta\,e^{in\eta}.
$$
Substitution gives $f_n''+2\tan\eta\, f_n'+(n^2-1)f_n=0$. On the cap $\eta=i\tau$, $\tau\to+\infty$, it decays as $e^{-(n-1)\tau}$, whereas the conjugate branch grows. The endpoint action gives the wave factor $\exp(iK_n q^2/(2\hbar))$ with
$$
 K_n=a^2 f_n'/f_n
 =\frac{n^2-1}{H^2 D_n}(-\tan\eta+i n),\qquad
 D_n=n^2\cos^2\eta+\sin^2\eta .
$$
The imaginary part is positive. Normalizing each conditional mode gives probability variance $s_n^2=\hbar H^2 D_n/[2n(n^2-1)]$. Conservation of the Schrödinger current follows directly since the velocity $a^{-2}\operatorname{Re}K_n\,q$ equals $(s_n'/s_n)q$. In particular, $q_{ni}=s_n(\eta)\xi_{ni}$ transports independent standard normal labels. This is not a real stationary Gaussian. The ratio of the absolute phase and log-amplitude gradients is $\tan\eta/n$ off the zero set. For fixed nonzero label the phase in units of $\hbar$ has magnitude $\xi_{ni}^2\tan\eta/(4n)$, divergent toward the future boundary. The conditional oscillator force receives a quantum-potential correction of relative size $(\operatorname{Im}K_n)^2/[a^4(n^2-1)]=n^2(n^2-1)\cos^4\eta/D_n^2$, vanishing at fixed $n$. This late-time criterion is not uniform in an unrestricted mode cutoff.

At finite cutoff the velocity field straightens under $q_{ni}=s_n\xi_{ni}$. The spatial Jacobian cancels all scale factors in the normalized densities, leaving background weight $C$ times product normal measure through every transverse graph in these coordinates. In particular a label-dependent crossing time introduces no extra weighting. On any closed subinterval of the expanding branch and even up to its future endpoint, $s_n^2\le C'/n$. Hence with Sobolev index $-s$, $s>1$, the expected squared weighted tail majorant is bounded by $C'\sum_{n>N}n(1+n^2)^{-s}$. The infinite sequence thus defines a measurable continuous path in that space almost surely, by uniform tail convergence under the common label law. A measurable once-crossing section pushes forward the same probability, so the total flux is $C$. Normalizing by $C$ is a convention conditional on the branch, not a determination of $C$ by the no-boundary wavefunction. For any finite selected set of classical long modes the remaining conditional quantum variables integrate to one.

No inference about relative weights of different backgrounds, the homogeneous zero mode, gravitational constraints beyond transport order or a fully decohered ensemble of all modes is needed for this narrower statement.
