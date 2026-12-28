# Depth obstruction for adaptive encoded layers on O(k) total physical sites

Equation (1) counts a choice at each of the N graph sites at each tick. An active-qubit cap alone does not bound that choice. For example, choosing k active labels among k² sites already permits at least k^k subsets by choosing one site in each of k disjoint groups. Whether connectivity to the interfaces eliminates this additional cost in general remains open.

Fix a physical interaction graph on $N$ sites with maximum degree $\Delta$. At each quantum tick allow disjoint local instruments on connected sets of at most $a=O(1)$ sites. Assume bounded site dimension and a fixed finite menu, including ancilla preparation, reset, idle, measurement, gates and all quantum recovery operations. A site slot can be reused. For the depth corollary all site slots ever available count towards N, even when idle. Allow unrestricted noiseless instantaneous classical processing including arbitrary randomization and choice of the next operations from the whole past. Count quantum operations including measurements in the quantum depth. This allows arbitrary spacetime detectors and teleportation paths.

The input is an encoded arbitrary $k$-qubit state. At output we compare the logical **channel** using a fixed decoder. Encoding and decoding may be global, different, and may use fixed auxiliary states. Any preshared state must be independent of the target, or its preparation must be included. We even allow a finite menu of $B$ interface pairs (including any classical program supplied to a free decoder), from which we permit arbitrary branch choices. One can supply the entire recorded finite transcript to a common decoder. Unrestricted permutations and single-qubit Clifford frames at **both** logical boundaries are free and counted separately. There is no free gate-dependent logical circuit at readout.

## Claim

For integers $s\ge1$, $T\ge1$, $2Ts\le k$, implementing all depth-$T$ matching circuits of CZ gates up to normalized Choi trace distance $1/16$ requires worst-case physical depth $t$ with
$$
 CNt\log(2+\Delta)+\log B+2\log(k!)+2k\log24
 \ \ge\ T^2\log(s!). \tag{1}
$$
Here and below the distance is half the trace norm of the trace-one Choi states. $C$ depends on the menu and arity. More precisely, the fraction of the family constructed below attainable at depth $t$ is at most the exponential of left minus right, capped at one. Padding variable branches with identity slots for this upper count is allowed.

For $N=O(k)$, $\log B=O(k)$, $s=\lfloor k/(2T)\rfloor$ and $8\le T\le k^{1-\delta}$ for fixed $0<\delta<1$, the bound gives
$$
 t=\Omega_\delta\big(T\log k/\log(2+\Delta)\big).
$$
Indeed the right side is $(1/2-o(1))kT\log(k/T)$ in this range. For bounded $T\ge8$ the leading coefficient $T/2$ exceeds two. For growing $T$ the two permutation costs are negligible. This includes growing polynomial depths, and the tolerance can decrease inverse-polynomially. At finite degree the multiplicative penalty is logarithmic even on an expander. At polylogarithmic degree it is at least order $\log k/\log\log k$. Constant quantum depth overhead in this model requires polynomial degree.

## Many separated target channels

Partition $2Ts$ wires into $T$ left and $T$ right groups each of size $s$. For each left-right group pair choose an independent bijection of its wires, on whose matched edges we apply CZ. Layer $h$ pairs left group $i$ with right group $i+h$ modulo $T$. Every layer is disjoint. The resulting $(s!)^{T^2}$ edge sets are distinct, with no repeated edges and no ambiguity from the order of commuting gates.

If two sets differ, their symmetric difference has a nonzero binary bipartite adjacency matrix $F$. The inner product of their normalized Choi vectors is
$$
 \mathbb E_{x,y}(-1)^{x^t F y}=2^{-\mathrm{rank}_{\mathbb F_2}F}\le1/2
$$
by summing the independent uniform signs over $y$ first. Spectator wires contribute one. Thus two target states have trace distance at least $\sqrt{3}/2$. The argument counts entangling patterns, so free relabelling of logical wires does not reduce the example to a routing permutation.

## Why a large adaptive decision tree does not defeat the count

Test the implemented channel on half of a maximally entangled input. Resolve every classical branch, including all choices of instruments, outcomes, corrections and final frame. Given a full transcript, the unnormalized reference-output state is determined by composing the associated trace-nonincreasing maps, the encoder and the decoder. Additional private classical randomness choosing that transcript contributes only a scalar. For a zero-probability transcript no normalized state is needed. In particular one does **not** count classical decision trees.

If the averaged state is within $1/16$ of a target, its overlap with that target projector is at least $15/16$. Some normalized transcript state has at least that overlap by linearity. Its trace distance to the target is at most $1/4$ by the pure-state fidelity bound. One normalized transcript state cannot witness two targets by the separation above. A continuum of classical random seeds adds no new normalized states once all physical choices and decoder inputs are specified.

Per site and tick the choices of a bounded connected support containing the site are at most $C_0(2+\Delta)^{2a}$, by describing a walk of a spanning tree. Local gate labels, operand order and classical outcome labels cost a further constant. Overcount inconsistent choices independently. The number of physical transcripts is at most $\exp(CNt\log(2+\Delta))$. Multiply by $B(24^kk!)^2$ for the free interfaces and frames. This proves (1). Known deterministic graph changes on a fixed schedule obey the same argument with the maximum over ticks. If graphs can be chosen freely, their choice must be counted too.

## Relation to fault tolerance

No faults is a permitted local stochastic distribution for every positive upper rate. Thus the bound obstructs the requested threshold simulation already in that case whenever the goal includes composition of arbitrary encoded layers with the above interfaces. The proof does not require, or purport to prove, a memory lower bound. In particular it differs from a separator bound for routing unencoded qubits. Background includes [quantum routing](https://arxiv.org/abs/2206.01766), [spacetime lifting](https://arxiv.org/abs/2606.06365) and [review 6261](https://github.com/OpenRSI-Foundation/physics-commons/issues/6261).

On a complete graph the logarithms cancel. The argument also leaves open unrestricted analog gate menus, arbitrary target-specific free encodings, or mere classical sampling of circuits on fixed initial states. A target-dependent decoding program requiring $b$ reliable bits can be priced by adding $b\log2$ to the count. An unbounded such program can itself implement the requested logical task. These limitations are why this is a partial answer.
