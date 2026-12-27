# A bounded-inverse syndrome condition for exact subsystem stability

## The perturbation class

For Brell's [fractal product code](https://arxiv.org/pdf/1411.7046), let $G$ be the retained carpet graph. Consider the vertex-pair qubits $V(G)\times V(G)$ in $T_0\otimes T^*_2$, one of the three physical summands. Keep a subset $A$ active. Along each row and each column require that every active site has an inactive site within graph distance $r$, a fixed constant, measured along that line. Allow **arbitrary interacting, noncommuting perturbations supported on $A$** with the exponential local norm in the problem. There is a threshold depending on $r,\mu$ and bounded geometry, independent of depth, below which the entire original multiplicity survives exactly after quasi-local dressing. There is an optional independent hole Hamiltonian described at the end.

For example let $D$ be a maximal set of vertices separated by more than $r$ and take $A=(V\setminus D)^2$. Disjoint balls of radius $\lfloor r/2\rfloor$ around $D$ have at least $1+\lfloor r/2\rfloor$ vertices on sufficiently large connected graphs. Thus the perturbed fraction of this **summand** can approach one as the fixed parameter $r$ is increased. There is no assertion of a uniform threshold in $r$.

## 1. Local coordinates

Write the commuting Hamiltonian in units $(I-S_j)/2$ with a harmless overall factor and shift. On vertex-pair qubits the two check families restrict to edge incidences along the two coordinate directions. Indeed the outgoing chain boundary on $T_0\otimes T^*_2$ is identity times vertex-to-edge coboundary, and the projection of the incoming boundary is edge-to-vertex boundary times identity. Other qubits in the checks are retained throughout.

On each line point each active vertex along a shortest descent to inactivity. Keep its outgoing edge as a pivot check of that family. Distinct outgoing edges are distinct checks. The binary incidence matrix of these edges on the active vertices has diagonal one and at most one off-diagonal one per row, pointing to a site closer to inactivity. It is triangular in distance order, with inverse given by summing along paths of length at most $r$. The transpose inverse is local too. Consequently the commutation matrix of the $2|A|$ pivots with the physical single-site X and Z generators on $A$ is square and invertible with bounded-range inverse.

Here is an algebra argument to avoid assuming a global local-Clifford encoder. Denote the pivots by $Z_i'$ and take Hermitian Pauli products $E_i$ on $A$ with syndrome exactly the unit vector $i$ on pivots. These exist with bounded support by the preceding inverse. To make them mutually commuting, set
$$
 X_i'=E_i\prod_{j<i:\,\{E_i,E_j\}=0} Z_j'.
$$
The added factors commute with $E_i$, and in any anticommuting pair exactly one extra minus sign has been inserted. Thus $X'_i,Z'_i$ are canonical Pauli pairs of bounded spread. Every operator on $A$ belongs to their algebra, by inverting the binary change of generators including Pauli phases. The embedding into the physical algebra and the expression of active operators in these coordinates expand supports by a bounded radius. In particular the exponential local norm stays bounded by $C J$ after rescaling, including for non-Pauli terms, since a unital matrix-algebra embedding preserves operator norm. No absolute sum of Pauli coefficients is required.

The full representation therefore factors algebraically into marker qubits and a multiplicity space. Write every remaining check as
$$
 S_j=T_j\prod_{i\in D_j} Z_i',\qquad
 D_j=\{i:\{S_j,X_i'\}=0\}.
$$
The $T_j$ commute with all pairs and each other. Sets $D_j$ have bounded size and incidence. Decompose the multiplicity space by their signs $t_j$. Relations can exclude some sign assignments. The all-plus assignment occurs, with multiplicity precisely the original ground dimension, since all marker pins there can be satisfied. In each nonempty sector the same marker perturbation $V'$ acts and the marker Hamiltonian is
$$
 H_t=\sum_i n_i+\sum_j (1-t_j Z'_{D_j})/2+V',
 \qquad n_i=(1-Z_i')/2.
$$

## 2. A uniform comparison with frustrated sectors

For any subset of retained **positive** clauses the unperturbed marker model with every pin present has a unique product vacuum. It obeys the local topological-order hypotheses of [Bravyi and Hastings, Theorem 1](https://arxiv.org/pdf/1001.4363) uniformly. Ground compression is scalar by rank one. All local ground spaces on enlarged boxes force the same pure vacuum on the interior by the pins, which gives the required consistency of reduced supports. The local gap is at least one by commutation and integer spectrum. One may pad the bounded-density four-dimensional embedding to a periodic box with decoupled pinned sites, group coincident constraints in bounded fixed-size cells and use a fixed thickening at the range scale. Equivalently use the commuting-projector version with boundedly many terms per cell, assigning each term a separate nearby box slot after fixed refinement. The exponentially decaying interactions can be grouped by anchor and enclosing box size with at most a constant rescaling and reduced exponent. These choices are uniform in which clauses are retained.

It follows that throughout any sufficiently small perturbation path of this model the ground state is unique and uniformly gapped. We will also use that its expectation of any fixed-size bounded local observable differs from the vacuum value by at most a constant times the perturbation strength. To see this, interpolate linearly, write the spectral-flow generator as the quasi-adiabatic time integral of the perturbation, and commute it with that observable. The Lieb–Robinson bound summed over the interactions at time $t$ costs at most $C J(1+|t|)^4$ by summing inside the light cone and its exponentially small exterior. A fixed gap filter with finite fourth absolute moment and integration along the unit path give the claim. The constants are uniform in the deleted set. See also the spectral-flow construction in [Bachmann et al.](https://arxiv.org/abs/1102.0842).

Let $B=\{j:t_j=-1\}$ and let $K$ be the pinned positive model with clauses in $B$ **omitted**, including $V'$. Define $R=\sum_{j\in B}\sum_{i\in D_j} n_i$ and $b=\max(1,\max_j|D_j|)$. The elementary diagonal inequality $(1+Z'_{D_j})/2\ge1-\sum_{i\in D_j}n_i$ implies for $0<\theta<1$
$$
 H_t\ge K-\theta R+\theta |B|I.
$$
$R$ has bounded interaction strength regardless of $|B|$. Choose $\theta$ small enough and then $J$ small enough that on $K-uR$ for $0\le u\le\theta$ every pin violation has expectation at most $1/(4b)$ by the preceding local estimate. Differentiating the simple ground energy gives
$$
 E_t\ge E(K)+3\theta |B|/4.
$$
On the other hand use the ground state of $K$ as trial state for the all-plus marker model. Its missing **positive** clauses have expectations at most $C'J$ since they annihilate the vacuum. Thus
$$
 E_+\le E(K)+C'J |B|,\qquad E_t-E_+\ge\theta |B|/2
$$
after decreasing $J$. The comparison charges only frustrated clauses. A global $O(J |A|)$ bound would not separate even one such clause.

## 3. Returning to the global qubit

The marker spectral flow for the all-plus sector from zero to $V'$ embeds in the physical algebra and acts trivially on the multiplicity factor. Its generator has uniformly bounded quasi-local **interaction strength** by the gap and locality above, and goes to zero with $J$. This is the usual path-generated notion of quasi-local unitary. No volume-independent bound on the total operator norm of its generator is claimed.

Call this unitary $U$. The physical ground projector is exactly $UP_0U^\dagger$. Hence the requested three compressed commutators vanish identically with $Q_{\rm loc}=I$, for any original global pair preserving the code space. There is no assumption of local indistinguishability of the large physical ground space.

The following extension allows genuine hole splittings. Take physical Paulis representing canonical pairs solely on a subset of hole qubits, commuting with all stabilizers and with the entire marker algebra. Add a local Hermitian Hamiltonian in the algebra of these pairs within the strength budget. For example one can take hole representatives supported entirely in the edge-pair summand: pair cycles about retained holes with dual crossing cochains in the other factor, and use the dual representatives for the conjugate operators. In the product complex a cycle tensor a cocycle is closed, and the commutation pairing is the product of the two evaluation pairings. A single elementary hole and a dual arc to a nearby different hole give odd pairing using the loop around the first hole. Such representatives commute with the vertex-pair errors and with every pivot. Their actions are on the $H_1(T)\otimes H^1(T)$ factor.

Algebraically a set of canonical pairs generates a full matrix factor in every nonempty spectator sector because the same Pauli relations hold there. Its Hamiltonian adds exactly the same ground energy to all sectors. In the original all-plus multiplicity choose $Q_{\rm loc}$ to be its ground projector tensored with identity on untouched holes. The same $U$ works even if the hole Hamiltonian has arbitrarily small gaps. This extension does not include coupling the hole Hamiltonian to the marker modes.

The unproved case is a general physical perturbation. Once both complete lines and hole degrees can enter the perturbation algebra, the local inverse or the spectator decomposition can fail.
