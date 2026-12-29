# An all-mode reduced loop cosmology

**Construction.** Take the flat, massless single-scalar model on a three-torus. Reduce the linear constraints first. Use the positive scalar-momentum sector of soluble loop quantum cosmology for the background, an unfolded gravitational clock, and translation holonomies of the reduced connections for *every* perturbation mode. A vacuum phase prescription below makes the infinite product propagator converge. The gradient term is retained at every wave number.

This is the gauge-fixed alternative in the question. It describes the background and the full linearized sector, with the usual quadratic Hamiltonian generating linear classical perturbation theory. There is no claim of an off-shell operator algebra for unreduced general relativity. The clock, high-curvature continuation, lattice and vacuum subtraction are part of the quantization choices. The model does not include nonlinear perturbation interactions or a self-consistent calculation of quadratic backreaction on all background observables.

## 1. Homogeneous clock and physical Hilbert space

Use $\hbar=1$, $\kappa=8\pi G$, $\lambda=\sqrt{\Delta}$, real Barbero–Immirzi parameter $\gamma>0$, coordinate volume one and $V=a^3$. Write $P>0$ for the homogeneous massless scalar momentum. With $\{b,V\}=\kappa\gamma/2$, the improved loop constraint in harmonic lapse has symbol
$$
             C_0=P^2/2-\rho_c V^2\sin^2(\lambda b),\qquad
           \rho_c=3/(\kappa\gamma^2\lambda^2).
$$
Use the soluble ordering of [Ashtekar, Corichi and Singh, §III](https://arxiv.org/pdf/0710.3565), with shifts from $e^{i\lambda b}$ and the volume flux. Set
$$
 K=\sqrt{12\pi G},\qquad x=K^{-1}\log\tan(\lambda b/2),\qquad
                              \tau=-x .
$$
The homogeneous constraint becomes the wave equation in $(x,\phi)$, with positive-frequency antisymmetric solution
$$
                 \chi=\big[F(\phi+x)-F(\phi-x)\big]/\sqrt2 .
$$
Use $e^{iP\phi}$ as positive $P$. There is just one independent chiral datum $F$, with Fourier norm proportional to $\int_0^\infty P|\tilde F(P)|^2dP$. Absorb the weight into its amplitude. This is the ordinary soluble LQC physical Hilbert space $L^2(\mathbb R_+,dP)$ in a different representation. At clock $\tau$ use the independent traveling wave $F(\phi-\tau)$, evolving by $e^{-iP\tau}$. Reconstruction of the reflected wave gives the antisymmetric solution above. Evaluating just $\chi$ at a fixed $x$ would lose information, most conspicuously at $x=0$. The unfolded clock keeps the orientation of propagation. Setting perturbations absent gives exactly the soluble homogeneous model, including its usual scalar-time observables by this unitary identification.

The reason for the clock is that on the positive-volume classical sheet $p_x=\sqrt{2\rho_c}V\sin(\lambda b)$ and $p_\tau=-p_x=-P$. The homogeneous constraint is equivalent to $p_\tau+P=0$ there. In this clock choose the relational background coefficient ordering
$$
 V(P,\tau)=D P\cosh K\tau,\qquad D=(2\rho_c)^{-1/2},
 \quad a=V^{1/3},\quad \frac{d\eta}{d\tau}=a^2/P .                 \tag{1}
$$
Indeed $\sin(\lambda b)=\operatorname{sech} K\tau$ and $d\phi/d\tau=1$ on the background. In conformal time $d\phi/d\eta=P/a^2$. Equation (1) quantizes the reduced clock-dependent volume by positive multiplication. It is **not** an identification of the usual quantum volume operator at fixed scalar time with a function of $P$. The new clock eliminates the need to prescribe a c-number background state or simultaneously diagonalize the volume at different scalar times.

## 2. Which degrees of freedom are quantized?

Use nonzero real Fourier modes on the unit torus, an orthonormal sine and cosine basis, and a fixed polarization frame. A homogeneous anisotropy is outside the specified isotropic background. At each nonzero wave vector there are six spatial metric configurations and a scalar. Internal rotations of a triad are removed by symmetric frame gauge, together with their Gauss constraints. The three spatial gauge generators and the Hamiltonian generator remove four canonical pairs. Concretely set the scalar shear coordinate and the two transverse spatial metric gauge coordinates to zero by spatial shifts, and set the scalar-field fluctuation to zero by the time displacement. Its coefficient is the nonzero background scalar velocity. The nonzero spatial wave number makes the spatial gauge invertible. The linear constraints then determine the four conjugate gauge momenta. A scalar has no transverse vector matter current at first order. Thus both vector pairs are constrained and gauged away. The three surviving configurations are the comoving scalar $\zeta$ and two transverse traceless amplitudes. The scalar matter perturbation is contained in the comoving combination, for example in spatially flat gauge its magnitude is $|\phi'/\mathcal H|\,|\zeta|$, with $\mathcal H=a'/a$ on a classical branch. Primes in this answer mean conformal derivatives. No physical vector mode has been dropped.

To exhibit the reduced canonical variables, write $q_{ij}=a^2[(1+2\zeta)\delta_{ij}+h_{ij}^{TT}]$ at linear order. Normalize polarization matrices to norm one. Classical scalar reduction gives $z^2=a^2(\phi'/\mathcal H)^2=6a^2/\kappa$ on either massless branch. In detail the scalar lapse and longitudinal shift are $n=\zeta'/\mathcal H$, $\nabla^2 B=-\nabla^2\zeta/\mathcal H+3\zeta'$ in conformal coordinates $N=a(1+n)$, $N_i=a^2\partial_iB$. These follow from the momentum and Hamiltonian constraints. Substitution and integration of the boundary terms give the scalar action $\tfrac12\int z^2[(\zeta')^2-|\nabla\zeta|^2]$ and the tensor action $\tfrac1{8\kappa}\int a^2[(h^{TT\,\prime})^2-|\nabla h^{TT}|^2]$. See also the [classical perturbation derivation](https://arxiv.org/abs/0907.5424). Write
$$
          Q_s=a\sqrt{6/\kappa}\,\zeta,\qquad
          Q_t=a h_t/(2\sqrt\kappa),\qquad \Pi_I=Q_I' .
$$
Integration by parts after this scaling gives the conformal Hamiltonian
$$
                 H_{I,k}=\tfrac12\left[\Pi_{I,k}^2+
                            (k^2+\mu)Q_{I,k}^2\right],
                         \qquad \mu=-a''/a.                        \tag{2}
$$
$k$ denotes the positive norm of the wave vector. A time-dependent canonical change in reduced variables shifts the clock momentum by its generating time derivative. Equation (2) includes that term. Equivalently do the reduction in the action before taking the canonical momenta.

These are flux and connection coordinates on the **linear reduced** phase space. Explicitly $\delta E=a^2(2\zeta I-h^{TT}/2)$ in symmetric frame gauge, so each $Q$ is a projected rescaled triad flux. In the same convention let $\mathcal K=\delta(A-\Gamma[E])/\gamma$ be the perturbed extrinsic curvature one-form. On a classical branch $\mathcal K_t=(h_t'+\mathcal H h_t)/2$ and $\operatorname{tr}\mathcal K=3\mathcal H\zeta-\nabla^2 B$ in the scalar sector. Thus
$$
 \Pi_t=\frac{a}{\sqrt\kappa}\mathcal K_t,\quad
 \Pi_s=a\sqrt{6/\kappa}\left[
 \frac{3\mathcal H\zeta-\operatorname{tr}\mathcal K+
                   \nabla^2\zeta/\mathcal H}{3}+\mathcal H\zeta\right].
$$
The reduced connection conjugate to $Q$ differs from a projected connection by a flux shift. Its exponential is the holonomy of this Abelian reduced variable. This is the linearized, gauge-fixed holonomy-flux algebra. No unreduced non-Abelian edge holonomy representation is presumed. The last change-of-coordinates formulas apply **before** loop modification on the classical branches. They are never evaluated by dividing by the bouncing Hubble rate.

Choose a smooth continuation of the reduced dynamics by using (2) with (1), with the same constant scalar normalization $z/a=\sqrt{6/\kappa}$. The perturbative action is now defined directly in these regular Darboux variables. In particular one does not set $z=a\phi'/\mathcal H_{\rm bounce}$. The resulting frequency shift is
$$
        \mu(P,\tau)=\frac{K^2 P^2}{9 a^4}
                       [4\tanh^2(K\tau)-3] .                       \tag{3}
$$
The gauge-fixed Hamiltonian through the retained order is $P+(a^2/P)\sum H_{I,k}$. This prescription could equally be parametrized with a single constraint $p_\tau+H_{\rm red}=0$. The local linear constraints are already solved. It fixes one high-curvature extension of the classical reduced action, without inferring a unique extension from homogeneous LQC.

## 3. Loop representation of the full reduced field

For each real mode represent flux $Q$ and reduced connection holonomies $U(s)=\exp(-is\Pi)$ by
$$
                Q|q\rangle=q|q\rangle,\qquad
                 U(s)|q\rangle=|q+s\rangle
$$
in the counting-measure representation. The commutator is $[Q,U(s)]=sU(s)$. The family is discontinuous at zero. Quantize $\Pi^2$ by $(2-U(\delta_k)-U(-\delta_k))/\delta_k^2$. For example choose
$$
          \delta_k=d_k/\sqrt k,\qquad
             d_k=\frac{\ell}{1+k/k_0},\qquad 0<\ell\le1
$$
in fixed comoving units with fixed $k_0>0$. The parameter $\ell$ is the strength of perturbation discreteness. Nothing requires the same coordinate length in each normalized mode. Work in the preserved lattice $q=\delta_k n$, $n\in\mathbb Z$. Other shifts are available prior to picking the sector. Every mode is a loop oscillator, including both real phases and both tensor polarizations. This basis choice can break continuous rotations between sine and cosine at finite spacing. The small-step limit restores the usual basis independence. The construction concerns linear reduction in a fixed spatial frame, without additional nonlinear zero-mode constraints.

Write $X=\sqrt k Q=d_k n$ and let $S$ shift $n$ by one. Then the quantum (2) is
$$
  k L_d(t),\qquad L_d(t)=\frac{2-S-S^*}{2d^2}
                    +\frac{1+t}{2}X^2,\qquad t=\mu/k^2,\quad d=d_k.
                                                                    \tag{4}
$$
The quantum parameter $P$ has not been replaced by its expectation. Use a direct integral over the exact homogeneous momentum. All constructions below are fiberwise in $P$ and do not mix the labels. In particular this is a linear theory on superpositions.

For $|t|\le1/2$ denote the lowest normalized positive vector of (4) without the factor $k$ by $g_d(t)$ and its eigenvalue by $E_d(t)$. Choose smooth $\chi=1$ for $|t|\le1/4$ and zero outside $|t|<1/2$. Use the subtraction
$$
    \frac{a^2}{P} k[L_d(t)-\chi(t)E_d(t)]
$$
as the clock Hamiltonian contribution of each mode. Outside the support the subtracted term is simply zero. This choice fixes the relative vacuum phases also between different background momenta. It is a reduced vacuum energy convention, without a claim to renormalize the complete gravitational stress tensor.

Take the incomplete infinite tensor product $\mathcal K_\ell$ of the countably many lattice sectors with references $g_{d_k}(0)$. This is the completion of tensors differing from those references in finitely many factors. The joint Hilbert space is $L^2(\mathbb R_+,dP;\mathcal K_\ell)$. No ultraviolet truncation occurs in its definition.

## 4. Proof that the dynamics exists

For each mode the diagonal time-dependent potential has an explicit phase propagator, even for an inverted oscillator or a sign crossing. In its interaction picture the kinetic term is bounded at fixed $d,k,P$ and strongly continuous. The time-ordered series defines a unique unitary propagator on compact time intervals. To combine all modes we need control of phases as well as occupation probabilities.

**Oscillator estimate.** For $|t|\le1/2$, $0<d\le1$,
$$
         \|\partial_t g_d(t)\|\le C                                      \tag{5}
$$
with a common constant. Each confining tridiagonal operator has compact resolvent and simple positive ground vector by irreducibility (or by the second-order recurrence and positivity of the heat kernel). Its lowest two eigenvalues converge as $d\to0$ to those of the continuum oscillator even along varying $t\to t_0$. Here are details. Sample smooth compact trial functions with normalization $\sqrt d$ for the upper bounds. For the lower bounds, normalized bounded-energy sequences have bounded discrete derivative and second spatial moment. Piecewise linear interpolants with height $d^{-1/2}$ times the coefficients have bounded $H^1$ norm and tight $L^2$ tails. Their step interpolants differ from them in $L^2$ by $O(d)$, so compactness gives orthonormal limits for the first two eigenvectors and the continuum form lower bound by weak lower semicontinuity. Min–max proves the asserted convergence. For $d$ away from zero the operators vary continuously on the common domain of $n^2$. Thus the gap has a uniform positive lower bound and the ground energy a uniform upper bound.

We also need $\|X^2 g_d\|\le C$. In the square of the operator, the cross term of the kinetic energy with $X^2$ is bounded below uniformly. Indeed, writing $x_n=nd$, the real part in the difference form splits into
$$
  \operatorname{Re}\big[(\bar f_{n+1}-\bar f_n)
                  (x_{n+1}^2 f_{n+1}-x_n^2 f_n)\big]
 =\frac{x_{n+1}^2+x_n^2}{2}|f_{n+1}-f_n|^2
    +\frac{x_{n+1}^2-x_n^2}{2}(|f_{n+1}|^2-|f_n|^2).
$$
The last sum is $-d^2\|f\|^2$. After the kinetic prefactor this gives the required bound. Use finite supports and graph convergence. Differentiating the isolated eigenvector equation with the real positive normalization now gives (5) by the inverse gap on its orthogonal complement.

**Infinite product.** Fix $P$ and a compact clock interval. For all sufficiently large $k$, $|t|\le1/4$ on it and $\int |\dot t|\,d\tau=O(k^{-2})$. Write $g(\tau)=g_d(t(\tau))$ and $y(\tau)$ for the evolved reference from any starting time. The phase-subtracted generator kills $g(\tau)$. Duhamel's inequality and (5) give
$$
          \|y(\tau)-g(\tau)\|\le
             \|g_d(0)-g(\tau_{\rm start})\|+\int\|\dot g\|=O(k^{-2}).
$$
The stronger estimate
$$
                     |1-\langle g_d(0),y(\tau)\rangle|=O(k^{-4})     \tag{6}
$$
follows because $\langle g,\dot g\rangle=0$ in real gauge. Indeed the derivative of $\langle g,y\rangle$ is $\langle\dot g,y-g\rangle$, with integrated magnitude $O(k^{-4})$. Its initial value differs from one by half the squared distance of two real normalized vectors, also $O(k^{-4})$. Replacing $g$ by $g_d(0)$ at the endpoint costs the same order by writing $y=g+(y-g)$.

There are $O(j^2)$ real modes in shell $j\le k<j+1$. Thus (6) is summable. Products of propagators with identity on the remaining modes are uniformly Cauchy on the reference tensor and every finite excitation, by multiplying the overlaps. They converge strongly on the full space. The same holds in reverse time, giving a strongly continuous unitary propagator with the composition law. The estimates are uniform for $P$ in compact subsets of $(0,\infty)$. Measurability follows from the finite products, and dominated convergence for the unitary fibers gives strong continuity on the full direct integral, including the homogeneous factor $e^{-iP(\tau-\tau_0)}$. One does not need a formal infinite sum acting on a common instantaneous vacuum. This proves well-defined reduced evolution for **all** wavelengths.

## 5. Limits and comparisons

**Ordinary fields.** Here is one precise continuum limit. At fixed $P$ and on a compact clock interval let $\ell\to0$. For each finite set of modes use sampling $\sqrt d\,f(nd)$ in $X$. The continuum oscillator with the same smooth frequency and scalar phase convention propagates Schwartz data to Schwartz data uniformly on compact times, as follows also by solving the linear classical symplectic system and using its quadratic unitary implementation. Applied to such an evolving vector, the difference Laplacian has sampled residual $O(d^2)$ in lattice norm by Taylor's formula and Schwartz decay. The subtraction error tends to zero by the eigenvalue limit proved above. Duhamel's inequality proves convergence of each finite set of propagators, including inverted low modes. Matrix elements of the sampled flux, its bounded exponentials and shifts rounded to the nearest lattice step recover the Schrödinger Weyl matrix elements on test vectors.

At the level of the field compare finite excitations above the corresponding reference products, using the pure frequency-$k$ oscillator ground state at $\ell=0$. The single-mode ground vectors converge under step interpolation by the same compactness argument. Their phases agree by positivity. The tails of all the evolution overlaps are bounded uniformly in $\ell$ by (6), also valid for the continuum oscillators by the continuous gap and moment bounds. First choose a common finite cutoff making the tails small, then take $\ell\to0$ for those finitely many modes. This proves the continuum limit on a dense family of vectors and for finite-mode bounded Weyl tests, with unitary control on the tails. The resulting reference product is the usual massless oscillator Fock representation on the torus for the rescaled fields. Compactly supported homogeneous wave packets in $P$ are handled by the same argument. The limit makes no assertion of unitary equivalence of the polymer and regular representations of the full unsmeared algebra at nonzero spacing.

For homogeneous packets sharply concentrated about $P_*$ the fiber propagators on bounded time intervals converge on fixed perturbation test vectors to those at $P_*$. This follows from strong continuity in $P$ and the uniform tail estimate. Finally the background obeys
$$
     \rho=P^2/(2V^2)=\rho_c\operatorname{sech}^2 K\tau,\qquad
     H^2=\kappa\rho(1-\rho/\rho_c)/3
$$
from (1). On intervals at $\rho\ll\rho_c$ its scale factor and the derivatives entering (2) approach the classical stiff-scalar solution with matched data. For instance take $\rho_c\to\infty$ at fixed $P_*$ and fixed initial low density, shifting the clock origin to that event on a chosen branch. The formulas converge with all derivatives on compact intervals away from the classical singularity. With the small perturbation step and a sharp background this is ordinary linear quantum field theory on the classical solution. A one-parameter implementation can take $\ell=\min(1,\lambda/L)$ with fixed macroscopic length $L$ as the homogeneous discreteness length $\lambda$ goes to zero. At fixed microscopic parameters the ordinary description is approximate for states smooth on the flux step. Low background density by itself does not remove all polymer effects in arbitrary lattice states.

**Dressed and hybrid limits.** At vanishing perturbation step with the homogeneous scale kept finite the construction gives a hybrid LQC–Fock system with the chosen reduced clock and ordering. Factorization around a sharply concentrated homogeneous packet gives fields on (1) with mass shift (3), the test-field dressed description for this continuation. Nothing in this limit equates the various mass prescriptions or higher moments of a broad quantum state. In particular a broad packet can entangle with the modes.

**Separate universes.** In the smooth, semiclassical sector dropping $k^2$ in (2) gives $(a^2\zeta')'=0$ and likewise for each unscaled tensor. The scalar solutions are $1,\int d\eta/a^2=\tau/P$ up to constants. On compact intervals this is the leading gradient expansion by continuous dependence of the ODE on $k^2$. The constant adiabatic mode agrees with changing local volume normalization at fixed clock in (1). This is the common separate-universe sector. Independent patch bounces with arbitrary fluctuating clock offsets do not follow: at fixed scalar time, varying the bounce time of a homogeneous trajectory gives a perturbation proportional to $\tanh K\tau$, outside the two displayed long-wave solutions. The clock choice and high-curvature normalization matter.

**Effective constraints.** The model agrees with classical reduced propagation in the joint classical limit. Its low-step propagation has positive spatial symbol $k^2$ even at the bounce. Thus it does not recover the usual real-connection effective equations with gradient multiplier $1-2\rho/\rho_c$ at high density. Matching an undeformed spatial coefficient alone would not determine the perturbation mass or an off-shell algebra. The construction makes a reduced choice rather than reconstructing constraints from an effective principal symbol.

### Context

[Seahra et al.](https://arxiv.org/pdf/1207.6714) studied polymer perturbations on a prescribed de Sitter background. For context on the cosmological alternatives see [Wilson-Ewing](https://arxiv.org/abs/1612.04551), [the review](https://arxiv.org/abs/2301.10215), [dressed propagation](https://arxiv.org/abs/1209.1609) and [long-wave evolution](https://arxiv.org/abs/2211.04500). Here the independent homogeneous datum remains quantum, all reduced geometric and scalar modes use loop sectors, and the clock and vacuum prescription provide an explicit untruncated unitary dynamics.
