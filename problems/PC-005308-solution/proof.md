# A relativistic three-hadron NBS Hamiltonian with a scattering prescription

The energy in the potential equation should be the **total energy** acting on the NBS wavefunction. In a three-body state the total energy does not determine two relative momenta or even a nonrelativistic hyperradial kinetic energy. A one-variable conversion of the Euclidean time derivative to that kinetic energy would lose information.

Here is a construction with an energy-independent nonlocal potential. It includes an overlap metric, the physical domain on which the potential acts, and channel injection maps. These extra data matter for extracting an amplitude. A wave-packet argument replaces a nonrelativistic large-hyperradius ansatz.

## 1. Domain and observables

Assume a positive transfer formulation, a vacuum with clustering, and stable external hadrons on isolated one-particle branches. Use a compact energy window $`I`$ containing the packets of interest in its interior. Work initially at a regulator and in a box. In the scattering limit assume the usual massive Haag–Ruelle hypotheses including disjoint velocity supports for a dense set of packets. No assumption of an asymptotic state for an unstable resonance is made.

Use equal-time gauge-invariant hadron operators. For a three-hadron sink $`O_\alpha`$ use a product at positions $`\mathbf x_1,\mathbf x_2,\mathbf x_3`$ on one slice. Fourier project the overall translation onto $`\mathbf P`$ and retain two relative coordinates, for example $`\mathbf x_1-\mathbf x_3,\mathbf x_2-\mathbf x_3`$. In momentum space use the independent $`\mathbf p_1,\mathbf p_2`$ and $`\mathbf p_3=\mathbf P-\mathbf p_1-\mathbf p_2`$. The label $`\alpha`$ includes interpolator, species and spin indices. Include other allowed channels in the same matrix, in particular two-to-three transitions and stable bound particles if accessible. Symmetrize identical particles or use labeled coordinates and impose statistics at the end. Use the full vacuum-subtracted sink-source matrices, retaining spectator contractions.

Let $`H`$ be vacuum-energy subtracted. Put $`P_I=\mathbf1_I(H)`$ and fix a positive Euclidean buffer $`\tau`$. In a box define

```math
Jf=\sum_\alpha P_I e^{-\tau H} O_\alpha^\dagger|0\rangle f_\alpha,
 \quad Z=J^\dagger,\qquad
 C(t)=J^\dagger e^{-tH}J,\quad G=C(0).
```

The column $`(Z|\nu\rangle)_\alpha=e^{-\tau W_\nu}\langle0|O_\alpha|\nu\rangle`$ is the equal-time NBS wavefunction with a known state-dependent constant. $`C(t)`$ is the band part of the Euclidean matrix at separation $`2\tau+t`$. The buffer keeps contact terms out of the time derivatives.

Choose the sources so that $`\mathcal H_b=\overline{\operatorname{ran} J}`$ is a reducing subspace for $`H`$ containing the scattering states being probed. Here is how to meet this condition instead of guessing that one sink per channel is sufficient.

* At finite dimension, require rank over all selected states, including the full multiplicities in degenerate eigenspaces of interest. Enlarge the sink set until the rank condition holds, or restrict to the generated sector. Missing overlaps within a degeneracy cannot be repaired by using more times.
* For a constructive reducing space, include the individual equal-time descendants $`(\operatorname{ad}_H)^j B_i^\dagger`$ of each single-hadron source $`B_i^\dagger`$ used in a product. The commutator of $`H`$ with the product is the sum of the three single-factor commutators. Hence the span after filtering is invariant under $`H`$ since $`H|0\rangle=0`$. In the band $`H`$ is bounded and self-adjoint, so the closure reduces it. One may use a countable set of smeared sources, with fixed row weights ensuring $`\sum_\alpha\|J e_\alpha\|^2<\infty`$. The weights can be undone on finite linear combinations. Work in direct integrals over total momentum for actual packets.
* Descendants are one-slice operators in a Hamiltonian lattice regularization. The source set also contains the almost-local one-particle creators used in Section 4, or converges to them in the indicated limits. Thus the filtered products approximating the in and out states belong to the reducing space. Completeness of this space in unrelated sectors is unnecessary.

## 2. Extraction and the time-dependent NBS equation

On the wavefunction image $`Z\mathcal H_b`$ define $`H_b Z\psi=Z H\psi`$. The map $`Z`$ is one-to-one there. In finite dimensions write $`G^+`$ for the Moore–Penrose inverse and $`P_Z=GG^+`$. Then

```math
H_b=-C'(0)G^+,\qquad
 e^{-a_t H_b}\big|_{\operatorname{ran}Z} =
 C(a_t)G^+\big|_{\operatorname{ran}Z},\qquad
 \langle\phi,\psi\rangle_b=\phi^\dagger G^+\psi .
 \tag{1}
```

Indeed $`Z^\dagger G^+ Z=1`$ on $`\mathcal H_b`$, by singular value decomposition. This proves (1), metric self-adjointness and equality of all band spectral multiplicities. Use $`-a_t^{-1}\log`$ of the second expression on the image for nonzero lattice time spacing. The transfer is positive in the stated metric, as is clear from whitening it to $`G^{+1/2}C(a_t)G^{+1/2}`$. The logarithm is never taken on kernel directions.

These formulas have an exact meaning without assuming a bounded inverse of an infinite-dimensional Gram operator. Complete coefficient vectors modulo $`\ker J`$ with inner product $`f^\dagger G g`$. They map unitarily by $`J`$ to $`\mathcal H_b`$, hence by $`Gf=ZJf`$ to the wavefunction space equipped with the transported norm. Define $`H_b`$ or its transfer there by the bounded forms $`-f^\dagger C'(0)g`$ or $`f^\dagger C(a_t)g`$. The metric in (1) is understood as an inverse-square-root quadratic form. This avoids multiplying arbitrary vectors by an unbounded pseudoinverse.

In the three-body channel define the diagonal free operator and the potential by

```math
H_{03}(\mathbf P)=\sum_{i=1}^3\omega_i(\mathbf p_i),\qquad
 \omega_i(\mathbf p)=\sqrt{m_i^2+\mathbf p^2},\qquad
 U=H_b-H_0\quad\text{on the image}.
 \tag{2}
```

Use the exact measured one-hadron dispersion at nonzero lattice spacing, and the analogous sum in every channel. Equation (2) is a coordinate-space kernel equation on the two relative variables after Fourier transformation. It gives

```math
(W_\nu-H_{0c})\psi_{\nu,c}
   =\sum_{c'} U_{cc'}\psi_{\nu,c'},\qquad
 (-\partial_t-H_0)\,C(t)=U C(t).
 \tag{3}
```

One can subtract a common rest-energy reference from both Hamiltonians and multiply the correlator by the corresponding exponential. Independent channel thresholds require compensating factors, so absolute energies are convenient. At nonzero $`a_t`$ use the transfer of (1) or its logarithm, with no expansion in velocities. Equations (1)–(3) are the energy-independent relativistic replacement for the three-particle potential equation. $`U`$ can be non-Hermitian in the naive coordinate norm. Only $`H_0+U`$ on the image needs to generate physical evolution. Neither $`H_0`$ nor $`U`$ separately need preserve that image.

The required band matrices are obtainable from positive-time Euclidean data. For example write $`x=e^{-a_t W}`$. At finite volume select the band with a continuous function of $`x`$ equal to the desired indicator on the discrete spectrum, choosing endpoints in gaps. Approximate that function times $`e^{-tW}`$ uniformly by $`\sum_j c_j x^j`$ on $`[0,1]`$. Each matrix is then a linear combination of raw correlators at $`2\tau+j a_t`$. Approximation error at most $`\epsilon`$ gives entry error at most $`\epsilon`$ times the geometric mean of the corresponding **unfiltered** diagonal buffer correlators. In infinite volume take bounded smooth approximations converging to the projector at spectral continuity endpoints. The spectral theorem gives strong convergence. With a fixed band, finite source spans increasing to the above completion give strongly convergent compressed transfer approximations there. The transfer on the band is bounded below by $`e^{-a_t\sup I}`$, so the logarithms on these spans converge strongly as well, by polynomial approximation. An ill-conditioned small Gram eigenvalue still requires data of sufficient precision. A fixed singular-value cut is a model truncation.

## 3. Isolating the three-hadron interaction

In an elastic three-particle sector extract each pair Hamiltonian from two-particle NBS data in the **same time frame**, for every needed total pair momentum $`\mathbf P-\mathbf k`$. Match the source choices and normalizations on clusters. Use pair bands containing $`I-\omega_k(\mathbf k)`$ wherever the decoupled pair-spectator spectrum contributes. Suppress statistics projectors in the formulas. For pair $`ij`$ with spectator $`k`$, write

```math
(U_{ij|k}\psi)(\mathbf p_i,\mathbf k)
 =\int\frac{d^3p_i'}{(2\pi)^3}\,
 U_{ij}^{\mathbf P-\mathbf k}(\mathbf p_i,\mathbf p_i')\,
 \psi(\mathbf p_i',\mathbf k),
 \qquad U_{ij}^{\mathbf P-\mathbf k}=H_{b,ij}^{\mathbf P-\mathbf k}-H_{0,ij}.
```

The pair acts trivially on the spectator's sink indices. Use the momentum sum in a box. Define

```math
U_{\rm three}=H_{b,3}-H_{03}-\sum_{ij|k} U_{ij|k}.
 \tag{4}
```

Specify off-image extensions when applying pair kernels to a general interacting wavefunction, e.g. use $`U_{ij}P_{Z,ij}`$ at finite cutoff. Formula (4) absorbs their convention dependence. One may keep all subtractions at finite basis size and take the limit only in the **sum**, which is fixed on the physical band. A unique continuum off-shell three-body force is not an observable.

For the cluster check, switch off interactions of the spectator. On the stable spectator branch the source map before total energy selection is a pair map tensored with a one-particle overlap, with the buffer factorizing. Restrict this tensor product by the total band in its spectral decomposition. Acting on it, $`H_{b,3}=H_{b,ij}^{\mathbf P-\mathbf k}+\omega_k(\mathbf k)`$, so the remaining three-body kernel vanishes on the decoupled states, with the other pairs free. The same check applies on separated cluster packets using clustering. This is why it would generally be wrong to insert an unmodified rest-frame pair potential even at $`\mathbf P=0`$. An equal-time wavefunction is not transformed into another equal-time wavefunction by a mere change of relative momentum. With coupled channels implement the same subtraction on spectator-diagonal disconnected blocks, including any pair conversion with that spectator. Keep number-changing connected blocks in the total Hamiltonian.

## 4. From Euclidean evolution to an on-shell amplitude

Here is a direct scattering prescription for (1)–(3). It resolves the issue of which asymptotic conditions to impose on the nonorthogonal NBS coordinates.

Choose smooth packets on isolated hadron shells with disjoint group-velocity supports within each asymptotic product. Normalize the one-particle creation overlaps from two-point functions, using $`d^3p/(2\pi)^3`$ packet normalization. In relativistic $`2\omega`$ normalization absorb the corresponding square roots into the creators. Use almost-local creators with energy-momentum transfer supported near the chosen shell patch so that their action on the vacuum is purely one-particle. The following specifies a one-slice implementation.

* In a local Hamiltonian lattice regulator one may smear a local operator by a Schwartz spacetime test function with smooth compact Fourier support near the patch. The smear is an almost-local operator at reference time zero. For a bounded finite-range regulator its equal-time approximants follow by restricting the Hamiltonian to successively larger balls in the smearing formula. For times smaller than a fixed fraction of the radius divided by a Lieb–Robinson velocity the replacement error is exponentially small, and the omitted tail is smaller than every inverse power by Schwartz decay. Spatial tails are handled in the same way.
* Each finite-ball operator is a one-slice matrix. On a bounded time interval its construction can use polynomials in the local Hamiltonian commutator with uniformly vanishing error. Thus one can expand it in equal-time sink operators before measuring the Euclidean matrices. This calls for the specified regulator and source matrix elements, not real-time scattering data. With gauge fields one can use a gauge-preserving electric representation cutoff for this bounded-operator construction, lifting that cutoff in the regulator limits. Alternatively take the almost-local property and spectral isolation as the usual Haag–Ruelle assumptions. A bare local field with uncontrolled multiparticle overlap cannot simply be substituted in a strong scattering limit.

Let $`f_t`$ denote the coefficients of the equal-time product of the normalized creators with packet wavefunctions multiplied by $`e^{-i\omega_i t}`$ on each leg. In the NBS coordinates the injection of this packet, undoing the Euclidean buffer **only in the band**, is

```math
\mathcal I f_t=e^{\tau H_b}G f_t .
```

It equals $`ZP_I`$ applied to the unbuffered source product. The physical scattering matrix is

```math
\boxed{\quad
 \langle g,S f\rangle=
 \lim_{t_+\to+\infty,\ t_-\to-\infty}
 \left\langle e^{iH_b t_+}\mathcal I g_{t_+},
 e^{iH_b t_-}\mathcal I f_{t_-}\right\rangle_b .
 \quad} \tag{5}
```

Indeed the two vectors are the isometric NBS images of the projected Haag–Ruelle approximants. Their strong limits exist by the massive scattering theorem, with Fock normalization. The fixed projector leaves the limiting states unchanged since the total packet energies lie inside $`I`$. This proves (5) without assuming a spherical six-dimensional outgoing wave. The lattice form of the theorem under precise shell hypotheses is given in [Bachmann, Dybalski and Naaijkens, Theorems 4.8, 4.9 and 4.13](https://arxiv.org/pdf/1412.2970). Full unitarity on a list of channels further requires asymptotic completeness in that sector. A missing open channel cannot be treated as an unstable external particle.

For any finite $`t_\pm`$, (5) is computable from the extracted transfer. In fact the form between the coefficient vectors is $`J^\dagger e^{(2\tau-i(t_+-t_-))H}J`$, so a second independent implementation uses polynomials in $`e^{-a_t H}`$ as in Section 2 on the compact band. No inverse analytic continuation of noisy pointwise amplitudes is assumed. The polynomial degrees and precision needed can grow substantially with time. Take the infinite-volume limit at fixed packets and finite times before the scattering limits. Remove regulator artifacts with the usual renormalized continuum assumptions, for example by extrapolating finite-time smeared matrix elements first. Packet tails and source approximations must be controlled at each fixed time. A recurrence in one finite box is not a scattering experiment.

Varying packets determines the scattering kernel distribution. In covariant normalization subtract the identity and disconnected two-body scattering times spectator deltas, with statistics permutations. The coefficient of $`i(2\pi)^4\delta^4(P_f-P_i)`$ in the remaining kernel is the connected three-to-three amplitude in the $`S=1+iT`$ convention. Include production amplitudes by different initial and final packet channels. In the continuum the packet states are the ordinary relativistic asymptotic states, so the resulting amplitudes have the relativistic transformation law even though (2) is frame dependent. One can then project on quantum numbers and investigate resonance poles by the appropriate coupled-channel continuation, with the usual need for finite-data controls.

The supplied matrix checks illustrate the metric, a rectangular band map, transfer logarithm, spectator subtraction with different allowed bands, and a connected perturbation. They are algebraic checks of the framework, not lattice measurements. No derivative expansion or precision claim about a particular resonance is needed for the construction.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
