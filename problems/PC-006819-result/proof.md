# A smeared finite-host force and torque trace with a fixed reference convention

Partial prescription at fixed smearing, mesh and host extent. The infinite-host and vanishing-width limits and identification with the continuum lossless-host trace of Reid et al. remain open.

Use the positive real part of the homogeneous host permittivity as the reference, with permeability fixed. The excess polarization determines the inclusion force and torque. The host is separately tagged and noisy. At regular frequencies a fixed finite matrix has a continuous zero-loss limit with an incident bath. This is not a continuum or infinite-host limit.

## Mechanical convention

Use a scalar homogeneous real positive reference permittivity $`\epsilon_b`$ and real permeability, and split the physical permittivity into this reference and tagged excess electric responses. For a homogeneous absorbing exterior fix the reference to its real part at each frequency on a band where that real part is positive. This choice is part of the observable, including for torque. Use peak phasors $`e^{-i\omega t}`$. For each material $`a`$ (including a tag for the host) let

```math
\rho_a=-\nabla\cdot P_a,\quad J_a=-i\omega P_a.
```

Use the time-averaged Lorentz force on these charges and currents in the reference medium. Integration by parts and $`\nabla\times E=i\omega B`$ give

```math
F_{a,j}=\tfrac12\Re\int P_{a,i}^*\partial_j E_i,\quad
\tau_a=\tfrac12\Re\int[(r-o)\times(P_{a,i}^*\nabla E_i)+P_a^*\times E].
```

The intrinsic term comes from differentiating the lever arm. All torque sums use one common origin $`o`$.

In a finite surrounding domain, adding the tags yields the surface integral of the reference Maxwell stress, by substituting the total tagged sources into Maxwell's equations. Its symmetric tensor is one half the real part of $`\epsilon_b EE^*+\mu_b HH^*-(\epsilon_b|E|^2+\mu_b|H|^2)I/2`$. Symmetry gives the moment identity too. Thus an inclusion force equals the total flux integral minus forces on all other tags inside. An infinite absorbing host may absorb essentially all escaping excess radiation. Assigning the remote stress integral to the inclusion alone would lose that recoil.

## Finite formula

Choose smooth real compact vector shapes $`b_i`$ of width $`a_0>0`$, separately labeled by material and $`L^2`$ orthonormal, for example disjoint translated normalized bumps times Cartesian axes. Project each local contrast or prescribed nonlocal response to a reciprocal passive matrix $`X`$ with independent material blocks. For a homogeneous host use equal response on all host cells. This specifies a spatially dispersive microscopic regularization. Resolve a finite host region first with a radiation bath outside, then increase the host extent. Alternatively use a finite periodic radiation box with limiting absorption and take the volume limit first. All identities below already apply to the finite open calculation.

Let $`G`$ map polarization to electric field in the real outgoing reference medium. Form $`G_{ij}=\langle b_i,G b_j\rangle`$ and $`G^D_{ij}=\langle b_i,D G b_j\rangle`$. For force take $`D=\partial_j`$. For torque component along unit vector $`e`$ take

```math
DE=[e\cdot((r-o)\times\nabla)]E-e\times E.
```

Use the same tests on the incident random field to form $`e_0,e_0^D`$. For material noise $`\xi`$ compute

```math
p=(I-XG)^{-1}(\xi+X e_0),\qquad f_D=e_0^D+G^D p.
```

If these maps from the stacked random input are $`A,B_D`$, the desired component is

```math
\tfrac12\Re\,{\rm Tr}(\Pi_a B_D C A^\dagger)
```

per frequency, where $`\Pi_a`$ selects the tag and $`C`$ is the input spectral covariance. Integrate with the same frequency measure as the covariance.

For definiteness take the real field to have two-sided thermal spectrum $`2\Theta_T(\omega)\Im G/\omega`$ on the positive axis, $`\Theta_T=\hbar\omega/(\exp(\hbar\omega/k_BT)-1)`$. With peak phasors integrated over $`d\omega/(2\pi)`$ on the positive axis use four times that two-sided spectrum. Use the identical factor multiplying $`\Im X_a=(X_a-X_a^\dagger)/(2i)`$ for each polarization noise block at its own temperature. Incoming fields and derivative tests are **joint** samples of the reference bath at the exterior temperature, obtained by testing its covariance on both arguments. Independent baths add. The thermal-only convention subtracts the entire zero-temperature result. A band-limited observable can be used, or integrate under the usual low-frequency integrability and polynomial high-frequency response bounds with finite temperatures.

## Coincidence and limiting checks

In Fourier space the reference electric multiplier is a transverse outgoing resolvent times $`\omega^2\mu_b`$ plus the longitudinal contact multiplier $`-P_L/\epsilon_b`$. Pairing with the rapidly decreasing transforms of both test functions makes the principal value and on-shell delta finite, even with the extra derivative or coordinate factor. No delta self term is silently deleted. Equivalently transfer the test derivatives to the shapes. Eliminating host cells by a Schur complement now produces a finite complex effective Green matrix **and** transformed noise. Treating that matrix as a bare point kernel without the noise would change the problem.

For example at common temperature the total field covariance follows from

```math
\Im[(I-GX)^{-1}G]=(I-GX)^{-1}[\Im G+G\Im X G^\dagger](I-GX)^{-\dagger}.
```

This is direct multiplication by the denominators. It displays the exterior radiation term that can otherwise be missed by setting loss to zero before doing a host integral. For matched real background and host excess $`i\delta I`$, fixed mesh and extent, let $`\delta\downarrow0`$ at regular frequencies. The host currents and their tagged mechanical contribution vanish in mean square for currents and in expectation for forces. The incident radiation covariance remains. The remaining formula is precisely the reference-medium Lorentz or enclosing-stress calculation for the same regularized bodies. At this point one can refine consistent body discretizations on a separated exterior stress surface wherever the exterior solution converges. An extension to an ideal infinite bath would require a further limit. One possible prescription sets equal remote and host temperatures and uses outgoing limiting absorption. The common-temperature part reduces by the displayed identity, while body temperature differences are compact sources. The local limit requires convergence of the retarded resolvents on the tested shapes, excluding lossless trapped poles or treating them by frequency smearing. No interchange of a divergent point-kernel integral and zero absorption is used.

## Why the reference is part of the observable

For a local dielectric and fixed physical solution change the real reference from $`b`$ to $`b+\Delta b`$. Inside the inclusion the tagged polarization changes by $`-\Delta b E`$. In the smooth local volume convention the corresponding force shift is
```math
 -\frac{\Delta b}{4}\int_{\rm inc}\nabla |E|^2\,dV .
```
The torque shift is its first moment about the chosen origin, since $`\Re(E^*\times E)=0`$. If the basis is smeared, the same variation uses the projected polarization in the bilinear tests above. For a lossless slab of relative permittivity four, with host two, the interior tagged force for a normally incident transverse wave is proportional to $`4-b`$ at fixed field. The vacuum choice therefore gives a factor $`3/2`$ compared with the host choice when the jump is nonzero. Only the latter gives the stress jump in the actual lossless surrounding medium. This is why the present convention fixes $`b`$ to the host real part. Taking a lossless limit at fixed matrices does not prove equality to a mesh-independent continuum trace.

## Context and sources

[Polimeridis et al., Phys. Rev. B 92, 134202 (2015), Eqs. (15)–(16)](https://arxiv.org/abs/1505.05026) already obtain a volume-current trace for nonequilibrium force from another body's fluctuating sources. Here the additional choices are a separately tagged noisy host, a finite spatial form factor and a joint treatment of the incident field and its derivatives for both force and torque.

Reid and collaborators identify the singular cancellation problem in a complex exterior. I avoid evaluating that coincidence limit by resolving the lossy host into material currents, and give the associated noise and momentum bookkeeping. No earlier Commons solution was located.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6819) · [arXiv 1708.01985](https://arxiv.org/abs/1708.01985)
