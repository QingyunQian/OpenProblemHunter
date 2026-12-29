# A matched proton stress coefficient in QCD with soft photons

## Definition and answer

Yes, as a matching coefficient for a specified external metric and a specified separation prescription. The charge does not have a finite, scheme-independent total forward $D$. Even removing just its classical $1/Q$ term is insufficient in quantum theory.

Assume physical nonzero masses, a stable proton (weak decays switched off), a gap to inelastic hadronic structure, and the ordinary low-energy expansion of QCD coupled to perturbative QED in a weak background metric. Work order by order in the electromagnetic coupling and in soft momenta below the gaps. Include any lighter dynamical charged species identically on both sides, or match below their thresholds. No chiral or massless-electron limit is taken. The argument needs no expansion of the proton in quark-level perturbation theory. It gives a definition and matching theorem, without evaluating a nonperturbative proton constant.

Use the complete renormalized Hilbert tensor with its metric couplings fixed. Put $Q=\sqrt{-t}$ and take the $D$ structure to be $\bar u'(\Delta^\mu\Delta^\nu-g^{\mu\nu}t)u\,D/(4M)$, with relativistic spinors of mass $M$. In the spin-averaged Breit frame the spatial part divided by $2E$ is
$$
S^{ij}(\mathbf q)=(q^i q^j-\delta^{ij}Q^2)\frac{D(-Q^2)}{4M}.
$$
The other conserved structures have a spatial factor of the mean momentum, zero in this frame. Project at **nonzero** $Q$. A forward matrix element itself would lose the entire structure.

## Charged external states

For definiteness use a common gauge-invariant infrared regulator, for example a Stueckelberg photon mass $\lambda>0$ with the regulator sector included in the conserved tensor. Take on-shell, residue-normalized massive-proton matrix elements at this stage. Divide every structure by the same renormalized elastic soft factor $Z_s(v',v;\lambda,\mu_s)$, defined by the incoming and outgoing timelike QED Wilson lines with the external leg factors and $Z_s(v,v)=1$. Fix its finite normalization, for example minimal subtraction of the cusp with that zero-recoil normalization. Remove $\lambda$ at fixed spacelike $Q>0$. Denote the result by a hat. Inclusive predictions would restore the soft factor together with real radiation under a stated detector resolution. No isolated charged pole in massless QED is assumed.

The reason this division works is separate from the reason for the $1/Q$ subtraction. At fixed $Q$, a photon much softer than all momentum transfers sees the external currents $eZp^\mu/(p\cdot k)$, with opposite signs on the two legs. Their signed sum is transverse. These leading factors give the logarithmic infrared divergences and exponentiate in the Abelian Wilson-line matrix element. A magnetic or structure coupling costs a soft momentum. At a gauge-invariant photon stress insertion carrying fixed nonzero momentum, the second photon cannot simultaneously go soft with the first, and a field strength contributes a derivative. This insertion supplies no additional external-line soft divergence. The same power counting can be applied after factoring nested eikonal subgraphs. This is the massive-particle soft factorization used, for example, in Hill's treatment of proton form factors. It removes regulator divergences at fixed $Q$. The region in which both stress-carrying photons have momenta of order $Q$ still exists as $Q$ decreases.

## A matching prescription that fixes the finite part

Use a generally covariant one-proton EFT containing the photon, the kinetic and spin terms, and all allowed local electromagnetic and metric couplings to the required order. The basis includes a scalar curvature coupling $R\bar N N/M$. Normalize its coefficient $C$ by requiring its flat-space one-graviton contribution to $D$ to be $+C$. Indeed the linear variation of the scalar curvature gives the transverse two-derivative structure above. Eliminate equation-of-motion redundancies and fix other curvature structures by separate projections. Match the mass, charge, magnetic moment and all lower-order vertices, including Compton seagulls, in the same scheme. The stress tensor must be varied from this entire action. Subtracting diagrams containing only a Maxwell insertion would generally omit required source terms.

Here is a recursive definition implementable in dimensional regularization with $\overline{\rm MS}$ for local EFT counterterms at $\mu$. Use a soft power counting, absorbing analytic power-counting-violating pieces into the local basis by a specified Taylor subtraction. Equivalently use the heavy-particle expansion of the loop integrands with dimensionally regulated soft integrals and minimal subtraction. I use this latter convention. At electromagnetic order $j$ let $L_j(Q;\mu)$ be the hatted EFT result at that order with the **new** finite local $D$ coefficient set to zero. Include all previously matched coefficients and counterterms, including insertions of lower-order $C$. Then
$$
 C_j(\mu)=\lim_{Q\downarrow0}\big[\widehat D^{\,\rm full}_j(-Q^2)-L_j(Q;\mu)\big].
$$
The order counts powers of $\alpha$ and the $j$ subscript denotes that order's contribution including its coupling. The tree normalization gives unit response to $C_j$ at this order. Retain every term in the spatial tensor up to and including order $Q^2$, including nonanalytic terms. One may keep additional orders before taking the limit. At $\alpha=0$ in the theory below all hadronic thresholds this assigns the QCD forward coefficient to $C_0$.

**Existence.** Temporarily choose an intermediate momentum scale much larger than $Q,\lambda$ and much smaller than a gap. Contract hard subgraphs to their Taylor vertices in external soft momenta. The gap permits this expansion for hadronic excitations. A near-on-shell proton propagator is a low-energy line and must be left unexpanded in its residual energy denominator. Soft graphs with any of these Taylor vertices are precisely EFT graphs. Inductively, all mixed regions through the specified order are therefore present with the same coefficients in the subtraction. One can perform the Taylor subtraction to successively higher order until omitted terms are $o(Q^2)$ in the spatial tensor. In particular the two-photon contribution starting at order $Q$ requires its first subleading order as well. Purely hard terms are local. Their spin-independent spatial part is analytic in $\mathbf q$, symmetric and transverse. Writing it as $a(Q^2)\delta^{ij}+b(Q^2)q^i q^j$ forces $a=-Q^2b$. The first remaining coefficient is thus $4M b(0)$ in the form-factor normalization. Higher Taylor terms vanish in the limit. Moving from the auxiliary scale separation to dimensional soft integrals changes local Taylor terms and fixes their finite assignment by the stated subtraction. This argument uses standard Wilsonian EFT locality and soft factorization order by order. It is independent of an assumption that the proton's entire soft response equals that of a point Dirac particle.

**Invariance and ambiguity.** With the same physical on-shell projection, reference soft convention, local basis and UV subtraction, changing a valid infrared regulator leaves the matching difference unchanged. All low-energy regulator dependence cancels in the matching and hard subgraphs admit the zero-regulator limit. Gauge-fixing dependence cancels by the electromagnetic Ward identities for the conserved insertion and the external-line factors. A finite soft redefinition smooth in $t$ with value one at zero recoil also leaves this leading local difference unchanged when used in both theories. Changing the local subtraction can instead send
$$
 L\longmapsto L+c,\qquad C\longmapsto C-c .
$$
This is allowed by $R\bar N N$ even for a perfectly conserved tensor. In particular $d(C+L)/d\log\mu=0$ to the retained order at fixed external soft convention. A change in the **full** microscopic coupling to curvature would change the response being matched and must be specified separately.

## Two independent checks of what must be subtracted

**Spatial tail.** Write $S^{ij}=(\delta^{ij}\nabla^2-\partial_i\partial_j)\Phi$ in position space. For $\Phi=A/r^n$, the pressure and shear in $S^{ij}=p\delta^{ij}+s(\hat r^i\hat r^j-\delta^{ij}/3)$ are
$$
p=\tfrac23 n(n-1)A/r^{n+2},\qquad s=-n(n+2)A/r^{n+2}.
$$
The Coulomb Maxwell stress $-E^iE^j+\delta^{ij}E^2/2$ has $n=2,\ A=\alpha Z^2/(32\pi)$ in rationalized units. Fourier transformation of $1/r^2$ gives $2\pi^2/Q$, hence $D_{\rm pole}=\pi\alpha Z^2M/(4Q)$. Its coefficient is determined by the physical long-range charge. The classical prescription proportional to $6p+s$ cancels this term because the multiplier is $3n(n-2)$. The $n=3$ tail associated with a momentum logarithm survives, giving a logarithmically divergent weighted radial moment.

**Point-spinor quantum check.** In units $\alpha/\pi$, for charge one and $\tau=Q/M$, the massless one-loop answer of Metz, Pasquini and Rodini, Eqs. (16)–(21), gives a finite matter part $-5/18$ at zero. For the photon integral put $y=(1-x)u,\ z=x/(1-x),\ v=u(1-u)$. This gives
$$
\int_0^1du\int_0^\infty\frac{g(z,v)\,dz}{z^2+\tau^2v},\qquad
g=\frac{4v}{(1+z)^2}+\frac{(1-4v)z^2}{(1+z)^4}.
$$
For $a=\tau\sqrt v$ the first kernel $1/(1+z)^2$ gives $\pi/(2a)+2\log a+1+o(1)$. Subtract its value at zero and its linear term on $[0,1]$. The constant remaining follows by integrating $-2/z+2/(1+z)+1/(1+z)^2$ with the singular piece canceled on $[0,1]$. The second kernel $z^2/(1+z)^4$ gives $1/3+o(1)$ by dominated convergence. The residual terms after the two subtractions are bounded by integrable functions uniformly in $0<a\le\tau/2$. Integrating over $u$ uses $\int\sqrt v\,du=\pi/8,\ \int v\,du=1/6,\ \int v\log v\,du=-5/18$, all on the unit interval. Thus
$$
 D_{\rm Dirac}=\frac{\alpha}{\pi}\left[\frac{\pi^2}{4\tau}
 +\frac43\log\tau-\frac{11}{18}+o(1)\right]+O(\alpha^2).
$$
For illustration a pole-plus-log prescription with logarithm $\log(Q/\mu)$ leaves $(\alpha/\pi)[-11/18+(4/3)\log(\mu/M)]$ at this order. Subtracting the entire point answer instead leaves zero for the point particle. This explicitly exhibits the finite convention freedom. The numerical check integrates the original transformed kernel with only its exact pole removed before quadrature. The Dirac constant is a check, not a substituted value for proton structure.

## Mechanical meaning

To the matched order restore $\widehat D=C+L+o(1)$ and hence the full transverse stress, then restore the external soft factors for the chosen observable. The leading local stress is the distribution $(\delta^{ij}\nabla^2-\partial_i\partial_j)C\delta^3(\mathbf r)/(4M)$. Its divergence vanishes identically, as does a compensating local convention shift. At finite resolution it is meaningful against a smooth probe, with higher derivatives suppressed by the EFT scale. A large-distance Maxwell field cut off sharply at an inner radius would generate a surface force unless completed by matching terms. Separately the matter and electromagnetic tensors exchange Lorentz force and need not be conserved. The construction uses the total tensor and assigns no unique spatial boundary or mechanical stability sign to the short coefficient.
