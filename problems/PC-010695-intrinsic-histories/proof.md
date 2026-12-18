# No invariant selection of a nontrivial classical past from the state and dynamics alone

A physical rule using only $(H,\psi)$ must respect simultaneous unitary changes of representation. There is a quantitative obstruction even if the output is only required to be unique **up to approximate coarse graining**. It holds in examples with deterministic moving trajectories and arbitrarily many perfect persistent records. I also give a split-independent set-valued test to distinguish the weaker question of finding candidates.

## An obstruction for every output on a stationary ray

Represent a history event at a common final time by the sum $b$ of its branch vectors. Its complement has vector $\psi-b$ with the final phase convention absorbed into $\psi$. For a decoherent family, events of any two coarse grainings of that same family have real nonnegative inner product, equal to the weight of the intersection. This is necessary even for a representation preserving only branch vectors, without preserving the projectors. Say that two descriptions can be jointly approximated with error $\epsilon$ if each required event vector can be matched within norm $\epsilon$ by the corresponding sum from one such family. One can allow an additional imaginary overlap error $\delta$ for the representing family. Uniform approximate additivity of **complex** decoherence functionals gives such a bound by decomposing the two events into their intersection and differences.

Take an initial energy eigenvector and put $P=|\psi\rangle\langle\psi|$. The unitary
$$
 V=P+i(I-P)
$$
fixes the state and commutes with the full dynamics. Thus an intrinsic selector of a single class must identify its output with the transformed output, at least to the extent of permitting one common approximation. Relabeling the histories is allowed. For any event of its output both $b$ and $Vb$ must then be representable. But
$$
 \operatorname{Im}\langle b,Vb\rangle=\|(I-P)b\|^2.
$$
If the event has weight $p=\|b\|^2$ and $|\langle b,\psi-b\rangle|\le\eta$, this yields
$$
 p-(p+\eta)^2\le 2\sqrt p\,\epsilon+\epsilon^2+\delta.
$$
Indeed the norm errors change the overlap by at most the two linear terms and one quadratic term. Thus even a binary event of balanced weight is impossible with vanishing errors. In the exact balanced case with exact representing family one needs $\epsilon\ge(\sqrt3-\sqrt2)/2$. The argument is independent of which family, observables, times or internal decomposition the selector computes. Even if only individually matched events are requested the obstruction remains, since any two events of one decoherent algebra have real overlap.

One can dispense with imaginary interference by taking instead $V=2P-I$. Then the real overlap is $2p^2-p$ at exact decoherence, negative for $0<p<1/2$. Thus a three-way branching of equal weights is obstructed even by the real-overlap test. These conditions ask equivalence to retain events at the requested macroscopic resolution. If discarding **all** distinctions is allowed, all families admit the trivial common coarsening and uniqueness has no predictive content.

## A moving closed example

For $m$ divisible by six and any $r\ge3$ consider $r$ registers each of dimension $m$. This presentation proves existence of records. No register labels are supplied to the proposed selector. Write $|j^r\rangle=|j\rangle^{\otimes r}$ and $S$ for the product of cyclic shifts of all registers. Choose a time-independent Hamiltonian by the spectral logarithm so $e^{-iH}=S$ in unit time, choosing zero on the eigenvalue-one space. The initial vector is
$$
 \psi=m^{-1/2}\sum_{j=0}^{m-1}|j^r\rangle .
$$
It is stationary. At integer times use the coordinate projectors of the first register. Every nonzero history is exactly $j,j+1,j+2,\ldots$ modulo $m$, has weight $1/m$, and has an orthogonal final vector. At each time **every** other register reveals the entire sampled past by subtracting known offsets. These records remain perfectly decodable after further evolution. Partition the initial angular coordinate into halves or thirds for balanced macroscopic events. Over $m$ steps the angle performs one deterministic classical revolution, with time step $1/m$ in period units. The measured coordinate can equally be represented by the sine and cosine of the grid angle.

Even the interpolating dynamics on each branch can be made narrow in the large-clock limit. Choose the logarithm with consecutive frequencies on the invariant repetition subspace. At real time $t$ the amplitude at grid offset $l$ from an initial packet is a phase times
$$
 m^{-1}\sum_{k=0}^{m-1}\exp(2\pi i k(l-t)/m).
$$
For circular distance $d$ in grid units from $t$ this is at most $\min(1,1/(2d))$ by the geometric sum and the sine chord bound (use one at $d=0$). Summing squared amplitudes times $(d/m)^2$ gives at most $1/(4m)$. Thus every individual reader's angular coordinate remains narrow about uniform rotation even between samples. An eigenstate of the full Hamiltonian can support nonstationary conditional histories.

Conjugating all readout algebras and projectors by $V$ preserves their sizes, pairwise commutation, independence as tensor factors, record fidelity, equations of motion and duration. It preserves $H,\psi$ themselves. The transformed family has all the same classical tests yet cannot share a decoherent refinement with the first to vanishing error. More importantly the first argument rules out **any other** intrinsic nontrivial choice on the same input, even one designed to break the tie by optimizing a dynamical score.

## The attainable set-valued alternative

If all successful candidates may be returned, a finite-resolution rule can be expressed without any prechosen subsystem split. For fixed physical resolution, duration, and record multiplicity, search over projective alternatives at the chosen mesh and over commuting full matrix subalgebras on the microscopic space. Require their joint representation to contain the tensor product faithfully, leaving arbitrary multiplicity. This can be expressed by matrix-unit equations, adjoints, identities and cross commutators. No factor coordinates are supplied. In each readout algebra at each later mesh time demand decoder projections for every earlier prefix which reproduce its propagated branch vector on the actual state to tolerance, uniformly over unions of prefixes. Require uniformly small complex cross overlaps for disjoint events, separated alternatives of nonvanishing weights and small total weight of paths outside the classical resolution tube. For example for a constant-velocity clock fit one common velocity and require all but the allowed weight to track the initial angle plus that velocity times elapsed time. A prescribed bounded-complexity class of update laws can be used in place of this clock test. Classical scales must be declared to give content to "approximately".

At fixed finite ranks and a finite mesh these are bounded matrix searches using only the propagators and initial vector, together with the operational tolerances. The prefix tests ensure independent readability since the squared norm difference bounds the missed component, and the readout probabilities differ from the corresponding coherent event probabilities by at most the norm error times the sum of the norms. One can retain all maximal solutions under refinement at these scales. This selection is covariant as a set. The example proves why reducing such a set to **one** equivalence class requires extra structure, such as physically specified spatial algebras, or a restriction on admissible input dynamics. The impossibility is not an objection to using those extra data in a laboratory.
