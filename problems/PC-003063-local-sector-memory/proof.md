# A local-memory criterion and mobile entangled pairs

Fix the physical sites, the ordinary charge block and the proposed projectors as in the card. Energy below means energy expectation per site. With bounded local strength and bounded preparation depth the energy density concentrates by disjoint light cones. All tests can use the actual couplings. A separate, stronger certificate holds for every choice of couplings.

## Exact test

On the chosen charge space use the Hermitian operator inner product $\mathrm{Tr}(AB)$ and $K A=i[H,A]$. Choose a real basis of Hermitian observables on a candidate window, compressed to this space. For each basis element $O$ solve the linear system
$$
 O=F+K Y,\qquad K F=0 .
$$
It is always consistent and $F$ is unique because $K$ is skew adjoint. This is a sparse commutator problem built by summing local actions. It can be restricted to the real span generated from $O$ by repeated applications of $K$ until closure. No separation of energy levels, nondegenerate gap assumption or energy eigenvectors enter. For any state the discrepancy between a time average to time $T$ and the expectation of $F$ is at most $2\|Y\|/T$ by integration. This supplies a checkable certificate even when $Y$ is found by an ansatz. If a proposed decomposition has norm residual $\eta$ and $F$ is exactly conserved, add $\eta$ to the error. A Hilbert–Schmidt commutant projection interpretation is useful here, but replacing the commutant of the particular sum by the intersection for its terms can lose signals.

For clarity here are the quantifiers turning this into an input test. For depth and gate geometry bound $b$, energy density $e$, width $\delta$, and a window, form in each proposed sector the set of vectors
$$
 (\langle F_j\rangle_\psi)_j,\quad P\psi=\psi,\quad
 |\langle H\rangle_\psi/L-e|\le\delta,
$$
where $\psi$ is parametrized by the allowed input and gates. Compare the two sets by **maximum** separation, taking zero if either is empty. The norm is the dual of the local operator norm, i.e. trace norm for differences of window states. Equivalently maximize the signed difference over a Hermitian contraction before compression. For algebraic data all finite comparisons reduce to polynomial feasibility (unitary gates by real and imaginary parts, contractions by positive minors, a finite union of layouts). This may take exponential space or worse. The question does not require polynomial cost.

For a fixed observable use the same scalar direction in every volume. The exact test is existence of fixed $b,e$, bounded support and an allowed observable such that
$$
 \inf_{\delta>0}\liminf_{L\to\infty}
 \text{maximum separation in that direction}>0.
$$
For size-dependent bounded probes maximize over the allowed windows and directions inside the finite test instead. Necessity follows by inserting the sequences. For sufficiency take $\delta=1,1/2,\ldots$ and increasing cutoffs beyond which at least half the common gap is attainable. Use the corresponding maximizers between cutoffs. A fixed sign can be imposed if desired. This is a limit criterion on finite interaction and preparation data, not a finite stopping algorithm for every unspecified infinite sequence.

A useful dual exclusion is $P(O-aI-cH/L-KY)P$ small in norm on both sectors with the same $a,c$ and bounded $c$ (the $Y$ may differ). For a uniform positive certificate one can instead compress $O$ to the two sectors and bound it on their energy slices, even pointwise in time. These tests also work for highly entangled projectors. Under sector equilibration, if the compressed infinite-time observables on each accessible slice have expectations uniformly within $o(1)$ of a sector ensemble value, the test simply compares those values. Without that hypothesis a preparation effect could masquerade as a sector effect. A uniform separation of the entire slices rules this out.

## A genuinely entangled example

Use an open chain with a vacancy and occupied states of species $A,B$, each with an internal qubit. Include as independent terms site species projectors, nearest-neighbor hopping of one species across a vacancy carrying its qubit unchanged (plus adjoint), and each of the four Bell projectors on an adjacent ordered $AB$, zero elsewhere. Take the hopping sum over internal labels as one generator per bond and species. Ordinary additive charges are species counts. In fact any uniform continuous on-site symmetry commuting with the individual terms must preserve the species, and its infinitesimal internal sum must be Bell diagonal. A sum of traceless one-spin terms has zero Bell diagonal and therefore vanishes. If discrete simultaneous Pauli parities are resolved, use an even number of identical dimers below, for which the two sectors have the same global parities.

Use $2m$ particles with ordered species word $(AB)^m$. In squeezed particle order each consecutive designated pair has a Bell label. These labels are nonlocal when holes intervene. Every term preserves the word and the labels. Within this word the projectors onto position configurations are products of site projectors. Hopping connects all configurations with identity transport of the ordered spins. Thus compressed matrix units between positions are in the generated algebra. Compress at a packed configuration and use the contact projectors to read every Bell label, then transport back. In particular each label string gives a full irreducible position block.

Use $m$ even, $L=2m+H_0$ with the number of holes $H_0$ tending to infinity and $H_0/L\to1/10$. **No basis of either fixed-label block can consist entirely of bounded-depth local circuit states.** Choose the configuration with the first particle at site one and all the rest packed against the right edge, leaving the entire gap of holes within pair one. Some basis vector must have nonzero amplitude there. Project locally onto occupancy of site one and full occupancy of that right block. The particle count forces the gap empty. The two spins across the gap are now a Bell pair. But in a bounded-depth state from a product input, site one and the right block have a product marginal by disjoint backward cones. Conditioning separately on their occupancies preserves product form, a contradiction. This argument concerns a basis for the sector. There are also easy preparations in it, for example the filled left block with parallel Bell gates on its pairs.

Compare all pairs $\Phi^+$ with all pairs $\Phi^-$. Choose unit hopping and zero other coefficients for the dynamics. The projectors are fixed for the whole independently tunable family. Both packed preparations have energy density zero. In either sector the positions evolve by spinless hard-core hopping, equivalent in ordered coordinates to free fermions (open boundaries, no passing). The vacancy expectation at any site at infinite-time average is at most
$$
 \frac{2H_0}{L+1}.
$$
Indeed on the one-body space the open sine modes have distinct energies $2\cos(\pi j/(L+1))$, and squared amplitudes bounded by $2/(L+1)$. The one-body hole matrix is positive of trace $H_0$ and evolves by conjugation, so the estimate holds for **every** state in the sector, without a many-body gap assumption.

Take the $\Phi^+$ contact projector at sites one and two. When both sites are occupied they contain pair one. Its mean in the first block is at least $1-4H_0/(L+1)$ after time averaging, while in the second block it is zero at every time. This also separates all stationary ensembles of the two blocks, including their normalized identity states at energy density zero. Even resolving the accidental spin degeneracy of the hopping sum is unnecessary. To give the Bell terms nonzero coefficients while keeping this witness, one can turn on arbitrary bounded contact energies for the two unused labels. The statements concern the specified family sectors and do not assert chaotic dynamics.

## Why a test on preparations is necessary

Keep just one pair and $L-2$ holes. The basis obstruction still holds, and both labels admit shallow preparations. Now the time-averaged probability of any particle in a window of $w$ sites is at most $4w/(L+1)$ by the same sine bound for particles. At fixed number the local vacuum is a separate block after tracing out the complement. Consequently the window state is within trace norm $8w/(L+1)$ of vacuum in either sector after averaging. Thus an exactly conserved and readable squeezed label can become invisible to every bounded probe.
