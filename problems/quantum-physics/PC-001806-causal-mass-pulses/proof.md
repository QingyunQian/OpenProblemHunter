# PC-1806 · Reference-sensitive mass pulses for massive real scalars under a weak-probe scaling

**Partial result.** Partial model only. The Hadamard reference is free input. The massless coupling vanishes, Dirac matter is not covered and requirement (iii) is addressed only under the stated c-dependent scaling.

Building on the cited causal measurement literature, I make the calibration dependence explicit and restrict the field and parameter claims.

## 1. Claim and physical postulates

[PC-1806](https://openrsi.foundation/openrsi-physics/commons/p/PC-001806/) is addressed here only for a family of massive real scalar models with explicitly scaled apparatus. It is for massive real Klein–Gordon fields (any finite number), including a scalar inflaton and its linear perturbations, on a prescribed smooth time-oriented globally hyperbolic four-manifold. Smooth background-dependent lower-order terms are allowed. It has extra physics, specifically a medium of spontaneous, finite-duration two-state probes. Their local rest directions, pulse profiles, exclusion scales and phase calibration are physical inputs. They have no adjustable dependence on the measured spectrum and are fixed independently of experiments performed on the field. There is no time slicing in the state-reduction law. A nonrotating cosmological medium can of course *have* a rest slicing. A general medium need not be hypersurface orthogonal.

This is a model proposal. It gives neither uniqueness nor evidence that nature chooses this model. No claim about an interacting Standard Model, Einstein-equation backreaction or a theory using the metric as its only background is required or made.

**Operator principle.** Couple universally to the response of the local matter action to a fractional change of all rest masses, holding the metric, fields and other couplings fixed. This is the scalar charge conjugate to changing the local rest-energy scale. With \(\hbar=c=1\), a minimal scalar contributes
\[
 A(x)=-\partial_{\log m}{\cal L}(x)=m^2\phi(x)^2 .
\]
Sum over species. For an affine expansion use the same expression in the full background plus field. Operationally the definition is by **smooth changes of the quadratic action**, avoiding the square of a field at an event as a state-update operator. The identity part of the charge is fixed by the probe phase convention below. The mass derivative has a direct check: on a slow particle the corresponding derivative of the energy tends to \(m\) in these units, with the same sign for both charges of a complex scalar treated as two real fields.

**Other postulates.** Each probe is prepared in the equal superposition of its two control signs \(b=\pm1\). Spacetime supports are compact. In branch \(b\) add \(-b g f(x)A(x)\) to the Lagrangian. Here \(f\) is a real smooth pulse. The probe reads out one real mass quadrature at a point in the common timelike future of its support. One of its two results actually occurs by the probability law below, even in a universe with no observer. The record can propagate only to its causal future. The apparatus is fundamental, with no accessible transverse control observable during the interaction. Only its commuting sign controls the coupling. The two-state description can equally be implemented as coherently copied signs sent out from a common past and recombined at the future readout. No postselection result is made available across the pulse at the time of interaction.

## 2. An explicit spacetime law for the medium

Here are detailed sufficient design rules. They also make the energy and causality assertions local on noncompact spacetimes.

* Specify a smooth future unit vector field \(u\) and a physical length scale. At each center \(x\) prescribe a small closed regular diamond inside a coordinate neighborhood, and a birth point and a readout point strictly before and after it. Enclose these in a compact packet \(K_x\). For example use normal coordinates from \(u(x)\), a small round spacelike base at the origin, and tips on the central timelike geodesic. Use an even time bump proportional to \(\exp[-1/(1-s^2)]\) for \(|s|<1\), zero otherwise, of integral one, and a radial Gaussian of scale \(r_C\) with a smooth outer cutoff. For definiteness multiply by a cutoff that is 1 up to half the outer radius and falls to 0 by that radius, using the integrated bump. Normalize the spatial profile to unit integral. Fit both widths strictly inside the diamond. Shrink locally where necessary, with positive lower bounds on compact sets. A fixed smooth family of such profiles and packet dimensions belongs to the medium. Use a fixed pure quasifree Hadamard reference state for phase calibration. It is never updated.
* For a concrete exclusion rule allow a slightly wider globally hyperbolic cone field \(\widehat g\) used solely for **spacing**. Such widenings exist. For example in a smooth Cauchy splitting with metric \(-\beta\,dt^2+h_t\), one can widen locally by increasing the lapse with a sufficiently small positive smooth margin. Equivalently use stability of global hyperbolicity. The spacing field is held fixed as a tensor and no splitting enters any computation. Choose bounded open buffers \(B_x\supset K_x\) with compact closures. Require
\[
 J_g^\pm(K_x)\cap\partial B_x\ \subset\ I_{\widehat g}^\pm(x).
\]
For any sufficiently small precompact ball about \(x\) this holds for a sufficiently small packet by compactness of the boundary, closedness of the causal relation and strict widening. Choose the sizes locally uniformly, with buffers bounded in radius in a complete auxiliary Riemannian metric, and inradii bounded below on compacts. Use preparations to the future of an initial Cauchy surface for the wider cones, retaining packets completely to its future. The surface specifies initial data only. The model also works in a finite experiment with the probe source switched on over a prescribed spacetime region.
* Propose centers by a Poisson process of intensity \(\nu\,d{\rm vol}_g\) in natural units and discard both members of each pair with intersecting closed buffers. This is a distribution of background apparatus independent of matter settings. In particular it is sampled *before* interventions. Thinning is not done conditional on outcomes or controllable activity. If there is a causal link from one retained packet to another, the curve's first exit from the first buffer and last entrance to the second imply \(x\ll_{\widehat g}y\). Hence there are no order cycles. On a compact observation domain there are finitely many relevant earlier packets. Indeed the relevant last buffers meet a compact causal past down to the preparation surface, and all their predecessors lie in a compact widened causal past. Packing bounds their number. For calculating a local output it suffices to retain its causal predecessors. The wider cones never transmit information.

These rules permit strong curvature and arbitrarily varying local rest directions. They admit many media just as a field equation admits different external potentials. Once the medium is given the distribution is fixed. In flat or spatially flat expanding homogeneous backgrounds one can use round spatial profiles in local physical distances in the comoving frame and proper-time bumps, with a wider speed \(2c\). Here and below a compact spatial box with periodic boundary conditions is also allowed. A sufficiently long light cone then covers the whole box. In this case a packet may use a whole spatial section with a compact time interval, taking its birth/readout far enough in the past/future for causal collection. Use a whole-space buffer interval enclosing that packet and satisfying the displayed exit condition. In this case the spatial topology itself tells which branch of this prescription to use once the pulse width covers the box.

## 3. The instrument, locality and energy

Let \(U_b\) be the in-to-out field scattering unitary for the signed mass deformation in the interaction picture. Choose its scalar phase so that the reference vacuum overlap is positive real. Use the undisturbed background and the specified pulse alone for this calibration, including when other instruments or external operations are present. For implementable affine bosonic Gaussian scattering the modulus of this overlap is positive: its squeeze factor is \(\det(1+\beta^*\beta)^{-1/4}\) for Hilbert–Schmidt pair block \(\beta\), multiplied by a positive Gaussian displacement factor. This removes even a finite vacuum phase ambiguity in interference. The record \(s=\pm1\) has Kraus operator
\[
 K_s=\sum_{b=\pm1}\frac{1+i s b}{2\sqrt2}\,U_b .
 \tag{1}
\]
Apply \(K_s\) with probability \(\|K_s\psi\|^2\) and normalize the resulting vector. Use the analogous density-operator rule for mixed states. Probabilities multiply conditionally. Direct multiplication gives
\[
 \sum_s K_s\rho K_s^\dagger=\tfrac12\sum_b U_b\rho U_b^\dagger,\qquad
 \sum_s K_s^\dagger K_s=1 .
 \tag{2}
\]
The sign \(b\) is a coherent control. It can be treated as a fair random classical variable **only** for unread records. In particular the selected law is nonlinear and informative. For \(U_b=\exp(-ibgM)\), it gives \(K_s=(\cos gM+s\sin gM)/\sqrt2\), with mean sign \(\sin(2gM)\) in a mass eigenstate. Repetition distinguishes different static mass profiles by the likelihood ratio of their sign strings whenever their response probabilities differ on a positive-rate set of probes. These log likelihood ratios have nonzero drift equal in magnitude to the corresponding relative entropy. Thus the posterior weights collapse with Born probabilities. The continuous limit below removes periodic response ambiguities for finite masses.

### Existence of the local unitaries

Here are details to specify the analytic inputs behind this construction. Use smooth finite-particle vectors over a pure quasifree Hadamard representation, or Gaussian Hadamard initial data. Smooth compact spacetime mass perturbations leave the principal symbol unchanged. Evolution is normally hyperbolic throughout. The incoming two-point function propagates as a Hadamard two-point function for the modified equation, by propagation of the Hadamard condition from a Cauchy neighborhood. In the outgoing free region its difference from the reference free covariance is smooth. The affine part likewise has smooth Cauchy data.

On compact Cauchy surfaces this directly gives implementation. In the real one-particle norm, locally \(H^{1/2}\oplus H^{-1/2}\) on field and velocity data, the continuous symplectic scattering map \(S\) has \(S^*S-1\) smoothing in the covariance pairing. In particular this difference is Hilbert–Schmidt. Symplecticity implies \(JS-SJ=S^{-*}J-SJ\) for the compatible complex structure \(J\), hence the commutator is Hilbert–Schmidt as well. The bosonic implementability criterion applies. The norm equivalence and the regular diamond duality used here are those of [Verch, Theorem 3.6 and preceding results](https://arxiv.org/pdf/funct-an/9609004). A packet implementer acts trivially by conjugation on the spacelike-complement Weyl algebra by finite propagation, so belongs to the regular diamond algebra by duality.

For a small packet on a noncompact surface one can do this argument locally. Enlarge its regular diamond slightly inside a precompact Cauchy chart, keeping room for the free data affected by the interaction on the base. Extend the local spacelike chart to a compact spatial manifold, extending the smooth lapse and positive spatial metric with a collar outside the causally determining region. In local orthogonal coordinates interpolation with a fixed product metric outside the collar does this, making the extension static beyond the time interval. Use a Hadamard state there, for instance propagated from the static past with positive mass. Transfer the resulting diamond unitary to the original diamond by local quasiequivalence of Hadamard representations on the common larger region. It implements the original transformation: on the base split arbitrary smooth compact data by a cutoff equal to one on the affected causal footprint, supported in the larger common patch. The outside part commutes with the local implementer and is unaffected. The inside part has the same scattering by domain of dependence. Weyl relations then give the assertion for all data. Choose the pulse support sufficiently far inside the base diamond for this argument. In the pure representation two implementations of the same action differ only by a scalar, already fixed above. For a finite collection of fields take products with the same control sign.

### Foliation independence and signalling

Order packets by actual causal links and their transitive closure. Any two orders of a finite such computation differ by exchanges of incomparable packets. Their localized \(U_b\)'s commute by locality. Consequently every joint record probability and the corresponding final state agree. The physical state used for a local prediction is conditioned only on records available in its past. There is no prescription to apply (1) instantaneously throughout the support when a slice first intersects it.

In particular commutativity for disjoint packets alone would be insufficient to exclude signalling *through* a large packet. The following is the within-packet rule. In each branch use the exact retarded field equation with the signed smooth potential. Intervening operations are causally implementable local instruments in small regions, with any extended controls and communication themselves subject to causal propagation. Insert them using the retarded fields pulled back to the incoming data. With several active controls use the **sum** of their prescribed signed potentials in the retarded equation. No instrument may act instantaneously on separated regions to communicate a setting. For example a local observable insertion \(D\) gives branch amplitude \(U_b D_b^{\rm in}\) with the incoming representation computed by that equation. Use the same readout matrix in (1) after all couplings. This defines intermediate predictions even if no single interaction picture on intermediate slices is used. Equivalent control histories transport a commuting sign from a common past and permit interference only upon causal reunion. Operations on the matter cannot change the control sign.

To form a marginal at a location, sum out unobserved probe readings. In particular any readout outside the location's causal past that could straddle its past boundary gives identical control signs on the two histories by (2). For fixed such signs the field has only a local scalar potential. In domain-of-dependence language its retarded equation propagates operations inside the original light cones, and spacelike local operations commute. Earlier readouts retained for conditioning have their *entire* couplings inside that past, so their interference terms cannot bring in an outside setting either. Equivalently pull an observable backwards through the finite history: inside a packet with no accessible readout it remains diagonal in the control, propagated branch by branch, while a readout that can enter the past adds at most its causal preparation region. Summing local instrument outcomes outside this past cancels them by completeness. This proves operational no-signalling, including for controllable perturbations during a pulse. Pre-existing correlations of the medium do not depend on those settings. No change of the external metric or of apparatus preparations is counted as a local operation on matter.

### Finite production

Use the stress tensor renormalized with the actual smooth local coefficients while the coupling is on, and the free tensor when off. Subtracting the *wrong* mass parametrix during a mass perturbation can create a spurious infinity. Each unread history is an ordinary smooth mass and source scattering history by (2), with a finite renormalized local stress and smooth renormalized Wick square. In particular the work term multiplying the derivative of the external mass squared is finite. On compact observations the packet count has a deterministic packing bound and the coefficients have bounded derivatives of every required finite order. The smooth outgoing remainders are locally uniformly bounded: propagate the initial smooth remainder after subtracting a local Hadamard parametrix to high finite order. Its source has bounded derivatives through the desired order by the transport equations, and finite-time hyperbolic Sobolev estimates on a finite cover give the bound. Equivalently the two-point Cauchy evolution has the universal Hadamard singularity with smoothly parameter-dependent remainder for these compact smooth coefficient families. Thus averaging has finite local cost. The proposal rate is finite per four-volume and the same holds for retained pulses. In a homogeneous box the expected added energy over a finite operating interval is finite, with finite production per volume and time. There is no assertion of a conserved global energy on a general spacetime.

Individual outgoing selected states also retain the Hadamard property. For a finite history each selected vector is a finite sum of branch vectors. For a smeared field acting on this sum the squared norm is bounded by a finite constant times the sum of the branch squared norms. In the localized oscillatory test for the two-point wavefront set this gives the same rapid decay on the forbidden frequency side as for the individual Hadamard states. More explicitly, on the allowed diagonal frequency cone the norm may grow polynomially, on the opposite one it decays rapidly, and Cauchy–Schwarz gives the two-slot bounds. Subtract a free Hadamard two-point function: the difference is symmetric by the common commutator and its possible wavefront directions have opposite frequency signs in the two slots, incompatible with symmetry. It is smooth. In this argument a zero covector in one slot is harmless because reversal of the slots still excludes the other nonzero direction. Normalize only nonzero-probability outcomes. Large conditional energy fluctuations have not been bounded uniformly over vanishing-probability selections.

There are related curved-spacetime collapse and local measurement constructions in [Juárez-Aubry, Kay and Sudarsky](https://arxiv.org/abs/1708.09371) and [Fewster and Verch](https://arxiv.org/abs/1810.06512). The additional features used here are a signed smooth local rest-mass deformation, controlled readout with a causal delay, and the following limit for the **selected** law.

### Dependence on phase calibration

The chosen Hadamard reference state is an **extra physical input**. Put $Z=\langle U_-\psi,U_+\psi\rangle$ with the inner product linear in its second slot. Rephase $U_+$ by $e^{i\theta}$. From (1) the record probability is
$$p_s(\theta)=\tfrac12-\tfrac{s}{2}\operatorname{Im}(e^{i\theta}Z).$$
Indeed the cross coefficient is $(1+is)^2/8=is/4$. The full possible spread in each probability under unrestricted relative rephasing is $|Z|$, whereas the unread channel (2) is invariant. This does not require every phase to arise from an allowed reference state. It shows exactly what depends on the calibration. No principle selecting that state on a general curved background is provided.

For $m=0$ the scalar coupling $m^2\phi^2$ vanishes. No corresponding Dirac construction is given. In particular the following argument uses an event intensity and coupling varying with $c$ and cannot establish requirement (iii) for an unchanged microscopic apparatus.

## 4. A scaled family with a mass-density CSL limit

Specify the weak-field medium in flat space, with \(\hbar=1\) and ordinary seconds. Take a finite periodic box first, on any finite time interval, and smooth states of a fixed finite number of particles. Let the medium be at rest. Write
\[
 L=1+\log(1+c/v_*),\quad R=r_C L,\quad \tau=R/c,\quad
 \nu=\nu_* L,\quad g=\sqrt{\gamma/\nu}.
\]
The fixed parameters \(v_*,\nu_*,r_C,\gamma>0\) set units and strength. Here \(\nu\) is per spatial volume and second, corresponding to \(\nu/c\) per invariant length-four-volume. This supplies **one** scaling law as \(c\) varies. It models more, weaker, shorter probes as the light propagation delay vanishes. At fixed finite event density the limit instead has jumps. Use the unit-integral time bump \(h_\tau\) of half-width \(\tau\), with the Gaussian spatial profile cut off at \(R\) as above and periodized, denoted \(G_R\). For large \(c\) take birth and readout at center time \(\mp 3\tau\) and buffer half-width \(5\tau\) over the entire fixed box. These satisfy the causal requirements once \(R\) exceeds the box diameter. The chance that any event is lost to spacing in this experiment is \(O(\nu^2\tau+\nu\tau)\), by counting close pairs and endpoint effects. It tends to zero, and the delays vanish.

Restoring units, the dimensionless fractional perturbation conjugate to rest **mass** is \(b g f/c^2\), where \(f=h_\tau(t-t_j)G_R(x-y_j)\). Thus the field equation in the pulse is
\[
 \ddot\phi+\big[\Omega^2+2mc^2 V(t)\big]\phi=0,\qquad
 \Omega=\sqrt{m^2c^4-c^2\Delta},\quad V=b g m f .
 \tag{3}
\]
Subtract rest phases. We show that, jointly for all records, one may replace a pulse by \(\exp(-ibgM_y)\) with
\[
 M_y=\sum_j m_j G(x_j-y),\qquad
 G(x)=(2\pi r_C^2)^{-3/2}e^{-|x|^2/(2r_C^2)}
\]
periodized in the box. Use flat free vacuum phase calibration.

**Control of pair creation.** Pass to frequency coordinates \((\Omega^{1/2}\phi\pm i\Omega^{-1/2}\dot\phi)/\sqrt2\). In the equation with \(i\partial_t\), the free blocks are \(\pm\Omega\) and the interaction rows are \((B,B)\) and \((-B,-B)\), with
\(B=mc^2\Omega^{-1/2}V\Omega^{-1/2}\).
Work in the free interaction picture. Each order \(j\) of the time-ordered expansion is dominated in momentum coordinates by a constant to power \(j\), times \(|g|^j/j!\) times the \(j\)-fold convolution of the absolute Fourier coefficients of \(G_R\). Their weighted \(\ell^1\) norms of any fixed order are uniformly bounded by smoothness and Gaussian tails. The external frequency multipliers have norm at most one after including the \(mc^2\) factor.

For a pair block from momentum \(q\) to \(p\), simultaneous translation of all \(j\) times differentiates the phase by \(\pm i(\Omega_p+\Omega_q)\). This derivative is tangent to every ordering face. Integrate by parts \(N\) times with **no ordering boundary contribution**. It costs at most \(C_N^j(1+j)^N\tau^{-N}\) in the above majorant, using a common compact envelope for \(h\) and its first \(N\) derivatives. Summing the series gives a bound by a convolution kernel of uniformly bounded \(\ell^1\) norm times
\([\,\tau(\Omega_p+\Omega_q)\,]^{-N}\).
Thus the pair Hilbert–Schmidt norm is
\[
 O_N\!\left(c^{3/2}(\tau mc^2)^{-N}\right)
\]
for \(N>3/2\), by summing \((1+|p|^2/(m^2c^2))^{-N}\) and bounding the sum over \(q\) by the squared kernel norm. Weighting by one outgoing energy costs only extra powers, removable by increasing \(N\). A rapid instantaneous unsmoothed mass quench would not justify this step.

**Particle block.** A term in the positive-to-positive block with any sign change is \(O((mc^2\tau)^{-1})\) in the summed series. Integrate once in the time of one sign change. The phase derivative has magnitude at least \(2mc^2\). The two endpoint faces have only \(j-1\) independent times and the derivative on the bump costs \(\tau^{-1}\). Bounding the remaining ordered integrals by \(C^j/(j-1)!\) after scaling gives the stated summable estimate. In the no-change terms the multiplier \((mc^2/\Omega)^{1/2}\) can be replaced by 1 with \(O(c^{-2})\) error from \(H^2\) to \(L^2\). Center the free conjugations at the pulse time. During the pulse the kinetic phase changes by at most \(\tau |p|^2/(2m)\). Telescoping with the weighted convolution bounds gives \(O(c^{-2}+\tau)\) error from the same domain. What remains sums to the ordinary multiplication phase since the multiplication operators commute. The cutoff error for \(G_R\to G\) is smaller than any inverse power of \(c\). Between pulses the free kinetic evolution differs from Schrödinger evolution by \(O(t c^{-2})\) on bounded \(H^4\) sets, from the scalar square-root remainder.

For clarity, these are sufficient estimates for the field instrument, not just for the classical mode equation. The transformed vacuum differs in norm from vacuum by at most a constant times the pair Hilbert–Schmidt norm, by the positive overlap convention and the squeeze determinant. On fixed particle sectors conjugate a finite product of creation operators. An annihilation admixture costs the pair norm, and the pure creation term is the symmetric tensor power of the particle block. The same bounds hold on superposed fixed-number data: contraction with a pair kernel is bounded by its Hilbert–Schmidt norm times the fixed number factors, and on the squeezed vacuum the extra fixed number moments are bounded, with the nonvacuum contribution \(O(\|\beta\|_{\rm HS})\) in each fixed number-weighted norm. This last estimate follows by expanding the Gaussian pair exponential for small pair norm. Alternatively first use finite Fourier sums and extend by isometry.

Except on a set of vanishing proposal probability there are \(O(L)\) pulses by the Poisson tail bound. Along any ideal sign history, the \(H^4\) norms of smooth particle data are bounded by a constant times \(\exp(C L |g|)=\exp(O(\sqrt L))\) by multiplication and free evolution. A telescoping sum of the above errors still tends to zero. There is no factor exponential in the **number of possible records**: before readout different sign strings are orthogonal controls with squared amplitudes summing to one. The error of the joint vector is bounded by the maximum branch error, and the readout is a unitary change of control basis followed by an instrument. This proves the replacement also for the state-valued output law. The same argument controls any finite set of observation times, with vanishing probability of a straddling pulse there.

**Diffusion and physical probabilities.** In the resulting Schrödinger experiment use independent fair readout signs under a reference probability and multiply the unnormalized state at each proposal by
\[
 \sqrt2 K_s=1+s gM_y-\tfrac12g^2 M_y^2+O(g^3).
\]
In a fixed particle sector \(M_y\) is bounded. The linear limiting equation under reference probability is
\[
 d\chi=\left(-iH-\tfrac{\gamma}{2}\int M_y^2\,dy\right)\chi\,dt
       +\sqrt\gamma\int M_y\chi\,dW_y ,
 \tag{4}
\]
with spatial white Wiener increments. For example, to check convergence in the free interaction picture, split the signed Poisson measure into the two orthogonal noises, its signed sum and its compensated count, each divided by \(\sqrt\nu\). The signed coefficient tends uniformly to \(\sqrt\gamma M_y(t)\), the count coefficient is \(O(\nu^{-1/2})\), and the compensator tends to the drift displayed. The signed noise on disjoint test cells converges to independent Gaussians by its characteristic exponent \(\nu\int(\cos(f/\sqrt\nu)-1)\). Iterating the bounded linear integral equation, the squared-mean Picard tails are bounded by tails of \(\sum C^j t^j/j!\) up to taking square roots termwise, by the stochastic isometry and the time-integral Cauchy inequality. At any fixed order approximate deterministic Hilbert-valued kernels on ordered simplexes by step functions on disjoint time cells. The isometry controls the approximation uniformly and the finite-cell convergence gives the limit. This proves finite-time joint convergence without assuming norm continuity of the free Hamiltonian.

Tilt by \(\|\chi\|^2\) and normalize. This is exactly the product Born rule before the limit. The reference fourth moments stay bounded on finite times, since the fair-sign mean fourth-norm multiplier is at most \(1+Cg^2\). Thus the tilt passes to the limit. Itô normalization and the change to the innovation noise give
\[
 d\psi=-iH\psi\,dt+
 \sqrt\gamma\int (M_y-\langle M_y\rangle)\psi\,dW_y^{\rm phys}
 -\tfrac{\gamma}{2}\int (M_y-\langle M_y\rangle)^2\psi\,dy\,dt .
\]
This is mass-density CSL, including its selected trajectories and the cross terms between different species. On removing the box, \(\int M_y^2dy\le(\sum m_j)^2\|G\|_2^2\) on Euclidean space. The same isometry argument passes to this limit for localized initial data: periodized free evolution on smooth rapidly decreasing inputs converges on bounded times by periodizing the Euclidean solution, and multiplication kernels converge in integrated squared norm by Gaussian tails. Use density and the uniform integrated bounds at each Picard order. The flat limit can be taken after sending smooth weak curvature to zero on the finite experimental domain. At fixed \(c\) this uses continuous dependence of the linear equations and profiles, with calibration tending to the flat vacuum calibration. In summary, hold \(v_*,\nu_*,r_C,\gamma\) fixed in the stated medium law and take the weak-field, \(c\to\infty\), and infinite-volume limits in that order. The convergence asserted is joint convergence at finite collections of observation times and for finitely many tested readout records. No path-space convergence or uniformity in unbounded time or particle number is needed.

## 5. Primordial prediction

Here is the observable prescription, including which variance to use. Consider canonical single-field inflation with matter potential \(m^2\phi^2/2\), in a prescribed spatially flat background \(a,\bar\phi\), with smooth regular initial data. Write \(H=\dot a/a\). Use the gauge-invariant scalar fluctuation \(Q\) equal to the inflaton perturbation in flat gauge, with unperturbed equation
\[
 D Q=0,\qquad
 D=\partial_t^2+3H\partial_t-a^{-2}\Delta+
 m^2-\frac{1}{a^3 M_{\rm Pl}^2}\frac{d}{dt}
                 \left(\frac{a^3\dot{\bar\phi}^{\,2}}H\right)
\]
where \(M_{\rm Pl}\) is reduced. This specifies the linear perturbation theory being quantized. Apply the matter mass response at fixed background to \(\bar\phi+Q\). The extra gravitational coefficient in \(D\) is held fixed. For unread records draw the medium and fair independent signs on retained probes and put \(\xi=\sum b_j g f_j\) in natural units. The exact branch equation of this quadratic perturbation model is
\[
 (D+2m^2\xi)Q=-2m^2\xi\bar\phi .                              \tag{5}
\]
The linear source and the scattering term are both fixed. The prescription does not permit switching between collapse on a chosen density contrast and collapse on its time derivative. All material profiles are set in proper lengths and times, for instance in the comoving medium of Sec. 2 with local widths shortened to fit the available causal neighborhoods. For a concrete homogeneous choice on a finite smooth inflationary interval, take the static widths of Sec. 4 in physical units, halve the time and space widths together until the packet, its base and the buffer below fit the background, and fix them for the interval. In conformal coordinates one can use supports inside distance \(\rho\) in both space and conformal time from their center, with \(\rho\) the maximum required comoving half-scale on the interval. A base ball of radius \(3\rho\), birth and readout at conformal times displaced by \(\mp4\rho\), and a buffer ball of Euclidean spacetime radius \(50\rho\) suffice for speed 2 widening. Indeed at buffer exit a causal ray from the packet satisfies \(|\Delta x|\le|\Delta\eta|+8\rho\), forcing \(|\Delta x|<2|\Delta\eta|\). Keep source centers in the interior admitting these buffers. Use a large periodic box if desired. Take an initial homogeneous Hadamard Gaussian vacuum, e.g. the Bunch–Davies prescription when applicable, and the same state for calibration.

Propagate the initial canonical pair by (5) to a final epoch with \(\dot{\bar\phi}\ne0\). Write \(L_\xi\) for its homogeneous solution map to the final field and \(d_\xi=-2m^2G_{\xi,\rm ret}(\xi\bar\phi)\) there for the particular solution. If \(C_0\) is the initial symmetrized covariance with zero initial mean, the connected curvature covariance predicted for a final field measurement is
\[
 C_{\cal R}=(H/\dot{\bar\phi})^2
 \left\{ {\mathbb E}[L_\xi C_0 L_\xi^*]
          +{\mathbb E}[d_\xi d_\xi^*]-{\mathbb E}[d_\xi]{\mathbb E}[d_\xi]^*
 \right\}.                                                   \tag{6}
\]
For statistically homogeneous isotropic data the dimensionless spectrum is \(k^3/(2\pi^2)\) times the spatial Fourier transform of the separation kernel of (6), with transform \(\int e^{-ik\cdot x}C(x)\,d^3x\). Equation (6) follows by averaging the Gaussian branch characteristic functions using (2). It includes conditional quantum variance as required by the Born distribution of the late record. It does not equate the measured spectrum with the variance of conditional means alone. All higher moments follow by averaging \(\exp(i Jd_\xi-\tfrac12 J L_\xi C_0 L_\xi^*J^*)\) before the curvature rescaling. For joint predictions involving the spontaneous records use (1).

For example at first order in the pulse amplitudes the sourced field is \(-2m^2 G_{0,\rm ret}(\xi\bar\phi)\). Its positive order-\(g^2\) contribution to the variance of a test mode \(J\) is exactly
\[
 4m^4g^2\,{\mathbb E}_{\rm centers}
 \sum_j |J G_{0,\rm ret}(f_j\bar\phi)|^2 .
\]
The scattering contributions at the same order are retained by (6). This illustrates why no independence of the *centers* is implicit in the observable. As usual the background history, initial state and model constants are inputs. Neither a fit of those inputs nor empirical viability is inferred from this existence construction.

### Reference notes

The cone widening used in Sec. 2 follows from [Benavides Navarro and Minguzzi](https://arxiv.org/abs/1108.5120). For the experimental context of collapse parameters see [Carlesso et al.](https://arxiv.org/abs/2203.04231). The self-consistent gravity program described in [Muciño et al.](https://arxiv.org/abs/2506.17149) concerns additional dynamical metric requirements outside this fixed-background construction.

For the ordinary perturbation equations and the relation between the flat-gauge fluctuation and comoving curvature used before adding the probes, see [Gordon et al., Sec. II](https://arxiv.org/pdf/astro-ph/0009131).

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001806/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14108#issuecomment-8209459555) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/c20b70eb4146f4f0c7fd10965f62dfb06ab86ca0/problems/quantum-physics/PC-001806-causal-mass-pulses) · [Sources and checks](README.md)
