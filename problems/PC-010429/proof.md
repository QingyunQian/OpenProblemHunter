# Sharp-basin history weights at fixed mesh and horizon

Limit (1) removes all cross terms at fixed mesh and horizon. The example specifies a junction without deriving it from a molecular Hamiltonian. It cannot cover long-time recombination of filaments below quantum resolution.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9599#issuecomment-8111123669) identifies the decoherent histories framework of Griffiths, Omnès, Gell-Mann and Hartle, Omnès on phase-space histories and the [fixed-length Egorov argument, Sec. 3.2](https://arxiv.org/abs/0704.1564). The additions concern the sharp null-boundary passage and the explicit reaction-tube organization of the history matrix.

## Resolution and geometry

Fix a finite observation horizon, smooth molecular Hamiltonian on a regular compact energy region, and its unitary semiclassical propagation $U(t)$. For example use a smooth confining potential and the nuclear Schrödinger operator, with trajectories at the chosen energy remaining in a compact set. Resolve the isomers by a finite measurable partition $B_i$ of nuclear configuration space, including a transition region if necessary. Boundaries are piecewise smooth. Write $P_i$ for multiplication by their indicators. Put $P_i(t)=U(t)^*P_i U(t)$. Use a normal initial state $\rho$, possibly a single packet. There is no absorbing Hamiltonian.

For a time mesh $t_0<\dots<t_n$, a tube of itinerary $\alpha$ has class operator and branch vector
$$
 C_\alpha=P_{\alpha_n}(t_n)\cdots P_{\alpha_0}(t_0),
 \qquad v_\alpha=C_\alpha\sqrt\rho
$$
in Hilbert-Schmidt space. Its final-space version uses $U(t_n)v_\alpha$. The positive effect $C_\alpha^\dagger C_\alpha$ describes the entrance aperture. Its coherent-state expectation is a phase-space picture of the incoming tube. The corresponding outgoing picture uses $U(t_n)v_\alpha v_\alpha^\dagger U(t_n)^\dagger$ and the same coherent probes. Refining one label splits a vector by linearity. Products of propagators and projections give the edges of a directed, time-labelled network. In Schrödinger form the transfer between adjacent basin spaces is $P_j U(t_{l+1}-t_l)P_i$. Incoming amplitudes with different earlier labels are kept separate until specifying which labels are read.

Store the overlaps $D_{\alpha\beta}=\operatorname{Tr}(C_\alpha\rho C_\beta^\dagger)$, a positive Gram matrix up to transpose convention. These are standard history operators. The application here is to a network of repeated entrances with a boundary-controlled passage limit and an interference test for basin memory.

## Probabilities of visits

For a subset of read times, collect fine words into classes $G$ that agree at those times. The probability is
$$
 \left\|\sum_{\alpha\in G}v_\alpha\right\|_2^2
 =\sum_{\alpha,\beta\in G}D_{\alpha\beta}.
$$
Indeed summing an unread label inserts identity. Squaring after summing reproduces evolution with just the specified records. In particular summing all prefixes before squaring gives the exact isolated final population. With every label registered the probabilities are the diagonals. In that experiment compress consecutive repetitions and delete the designated transition label, compressing again if needed. Sum the corresponding diagonals for the first $r$ visited basins, including a terminal no-further-visit bin. This computes waiting, return and route statistics without a Markov approximation.

An arbitrary grouping of fine words into routes need not be a measurement. In an unmonitored molecule a probability additive for **every union** of a proposed route partition exists with those squared branch norms exactly when the real parts of the inter-route overlaps vanish. Necessity follows by testing pairs and sufficiency by expanding the square. Thus one must distinguish the amplitude for a first passage from a claim of an unobserved classical arrival time. The sum of absolute off-diagonal entries over a group bounds the error of replacing its coherent weight by the diagonal one.

## Passage limit

Assume the initial family is microlocally energy confined with semiclassical probability measure $\nu$, and the push-forwards at each sampling time give zero mass to basin boundaries. The latter holds for a regular microcanonical distribution with transverse boundaries. Assume the usual fixed-time Egorov theorem for smooth compact phase-space observables in this energy region. Denote the classical flow by $\Phi^t$. For **fixed mesh**,
$$
 D_{\alpha\beta}\longrightarrow
 {\bf1}_{\alpha=\beta}\,
 \nu\{z:\pi_x\Phi^{t_l}z\in B_{\alpha_l}\ \forall l\} . \tag{1}
$$
For smooth partitions the semiclassical product calculus and Egorov give the integral of the product of the symbols of the two words along the flow, including both copies. To justify sharp labels, approximate each indicator by a bounded smooth cutoff between zero and one, equal to it outside a thin boundary strip. Telescope from the right in a word. Factors to the left have norm at most one. The squared Hilbert-Schmidt error at one replacement is bounded by the expectation of a smooth enlarged strip majorant between the already smoothed prefix and its adjoint. For *fixed* strip width the upper limit is at most the classical strip mass, by the same smooth product argument. Spatial cutoffs may be inserted outside the compact propagated energy region with errors tending to zero by confinement. The finite sum of square roots tends to zero as the widths shrink. Cauchy-Schwarz transfers the result to the Gram entries. Products of exact indicators now vanish for different words and square to themselves otherwise. This proves (1) even when the classical cylinders have many disconnected narrow filaments. For coherent probes away from all pulled-back boundaries the same argument with point measure yields precisely the classical entry indicator.

Suppose almost every trajectory has finitely many basin changes in the horizon, transversal, separated in time and away from the endpoints. On nested refining meshes each such trajectory eventually has exactly the correct compressed sequence, with entry times converging within a mesh spacing. Dominated convergence after (1) gives the classical joint law of any fixed finite sequence of visits and continuity sets of entry times. Conditional transition probabilities follow whenever the denominator has positive limiting mass. Finite-horizon coherent unions and monitored histories agree in the first limit. One may also choose a diagonal sequence of sufficiently small Planck constants at successive mesh resolutions by making the sum of the finitely many Gram errors less than the inverse mesh index. Taking infinitely frequent sharp observations at fixed Planck constant is not justified and can cause Zeno inhibition. This result does not assume uniform semiclassics through arbitrarily long chaotic times.

## Testing memory

Compare origins $i,j$ with normalized preparations, conditioning on the same observed intermediate basin if desired. If conditioning, normalize at that actual record and continue from the resulting state. For each final basin $b$ write the diagonal sum as $d_i(b)$ and twice the sum of real unordered cross terms in that final group as $h_i(b)$. Then the operational memory, the optimal classical distinguishability of origins from the exit, is
$$
 M_{ij}=\tfrac12\|d_i-d_j+h_i-h_j\|_1.
$$
It is zero exactly when the interference difference cancels the diagonal contrast. In particular with perfect diagonal mixing it is entirely the cross-term difference. A sufficient bound on the change from diagonal memory is half the sum of both sets of absolute off-diagonal entries. This test uses coherent propagation and makes no assertion that chaotic scattering always erases memory.

For an explicit junction let the two orthogonal incoming origin modes in one basin pass through a balanced Hadamard splitter, two unresolved arms with relative phase $\phi$, and a second Hadamard to two exits. Each diagonal exit vector is $(1/2,1/2)$. The coherent vectors are $(1\pm\cos\phi,1\mp\cos\phi)/2$. Thus identical classical branching permits any memory from zero to one. If the arms carry normalized internal marker states with overlap $\zeta$, memory becomes $|\operatorname{Re}(e^{i\phi}\zeta)|$. This follows by tracing the marker in each cross term. Concatenating junctions uses the same transfers with new path labels, so a later recombiner can recover memory absent from earlier populations. This junction illustrates the mechanism. The molecular limit above follows from the Hamiltonian flow independently of this example.
