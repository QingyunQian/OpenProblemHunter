# Selecting tensor factors by predictive copying

Here is a dynamical selection rule. It returns a preferred class, with an explicit certificate for each accepted split. It can also find that the proposed scales are inappropriate. The inputs besides the Hamiltonian and initial vector are operational scales, including a duration, fragment sizes and resolutions. There is no universally unique named tensor factor determined by the abstract pair alone.

## Search on the region

Use a finite microscopic region, or a specified finite energy truncation with leakage included in the error. Vary a tensor identification of the space with a system, a residual environment and a succession of disjoint banks of small fragments. Each bank has at least two separate readers. This is a search over unitaries, including changes that entangle a candidate system and environment. Require a single identification throughout the run. Fix a budget for register dimensions, a minimum number of macroscopically distinct packets and a resolution below their separation. Fix a time mesh $0=t_0<\cdots<t_N$. The following criteria are sufficient. They deliberately demand more than near-purity on one orbit.

* In the candidate split use orthogonal system packet spaces $P_j$ and environment ready space $D_0$, with the banks blank. The actual initial vector must be within norm $\epsilon_0$ of a normalized vector $\phi$ in $(\bigoplus P_j)\otimes D_0$ with the blanks. Require several separated labels with weight at least $p_*>0$ in $\phi$. Take the occupied input code $\mathcal C$ to be this whole product subspace, not just $\phi$. Denote the input packet restrictions on it by $E_j$.
* Use fixed system macroscopic observables $Z^a$ in the candidate coordinates. One can scan these too, within a prescribed class such as normalized sums of bounded single-register observables. Fix physical units and a low-parameter family of classical flows in advance. Require distinct initial centers $z_j$, significant motion over the interval for a positive fraction of the initial weight, and one common flow $z_j(t)=\varphi_t(z_j)$. To avoid a trajectory lookup table, one may for example use a fixed degree and coefficient budget for the vector field on a compact domain. Symmetry-related or reparametrized descriptions can be retained.
* Let $V_0$ include the code and choose isometries $V_k$ of the code into the whole region. With $U_k=\exp[-iH(t_k-t_{k-1})]$ in these coordinates, require
$$
 \|(U_kV_{k-1}-V_k)\|_{\rm op}\le d_k .
$$
For each packet the range of $V_kE_j$ must have all future banks blank and all already written fragments in the local decoder subspaces for label $j$. In a given fragment these subspaces are orthogonal and fixed from the time of writing onward. A label may encode an initial phase-space cell whose successive centers need not be distinct at every time. Require the operator inequality on the input code
$$
 E_j V_k^\dagger \sum_a (Z^a-z_j^a(t_k))^2 V_k E_j\le w^2 E_j .
$$
Include $k=0$. The conditions allow internal packet entanglement, environmental memory and imperfect copying through the defects $d_k$. They examine the Hamiltonian on an entire set of counterfactual inputs. They do not take a list of branches produced by an actual measurement as data.

For example rank splits by minimizing $\epsilon_0+\sum d_k$ subject to the fixed width and capacity constraints. Use increasing numbers of readers or smaller $w$ as secondary tests. A further physical tie breaker can minimize the squared Hilbert–Schmidt weight of high-body terms of $H$ in the chosen microscopic registers. Varying the split must also transform $H$ and the state. One may require a locality budget from the outset. With fixed dimensions, ranks, compact parameters and closed inequalities these searches attain their minima by compactness. The defects are singular values, tested without simulating a measurement on the real system. For fixed algebraic propagators and centers the finite feasibility problem is semialgebraic. No efficient optimization is assumed.

## Guarantees for the actual dynamics

Let $\delta_k=\epsilon_0+\sum_{l\le k}d_l$. A telescoping sum of isometries bounds the true vector's distance from $V_k\phi$ by $\delta_k$. In the latter vector every reader reports the same label, with probabilities $p_j=\|E_j\phi\|^2$. The actual simultaneous readout differs in TV by at most $\delta_k$. Disagreement has probability at most $\delta_k^2$ by projecting onto the forbidden subspace. Tracing out just one untouched reader removes all cross terms of the ideal packets. Thus the reduced actual state on the remainder is within trace distance $\delta_k$ of their incoherent mixture.

Condition on any single reader returning $j$ at time $k$. Projection leaves the vector within $\delta_k$ of $V_k E_j\phi$. For $p_j>\delta_k^2$ the normalized vectors differ by at most $2\delta_k/\sqrt{p_j}$ by the triangle inequality for norms. In particular for each observable the measured probability outside distance $b$ of its classical center is at most
$$
 w^2/b^2+2\delta_k/\sqrt{p_j}.
$$
There is also a sequential interpretation. Coherently copy a reader at each time to a fresh log. The ideal paths have identical log strings within each packet. The same telescoping proof, now with these extra isometries, gives total final error at most $\delta_N$, since each defect is bounded on the entire code and tensoring with the previous log leaves the operator norm unchanged. This bounds mistakes without assuming statistical independence of successive records.

For a continuous-time guarantee between readings, evolve the ideal packet at the preceding reading under the exact unitary. The RMS deviations of its coordinates increase in Euclidean norm by at most
$$
 (t-t_k)\left(\sqrt{\sum_a\|[H,Z^a]\|^2}+\sup\|\dot z_j\|\right)
$$
in units with $\hbar=1$, by integrating the Heisenberg equation. The bound applies also to a label read at $t_k$ with the same conditioning correction. One can replace each norm by its bound on the intervening evolved ranges. Check this extra mesh error if continuous predictability is required.

## Why these are pointer spaces

Fix the split and a written bank, and give an observer access to the system alone or to any tensor group omitting one complete reader. For the ideal isometry, the pullback of **every** effect available to this observer is block diagonal in $E_j$, because cross terms vanish on the omitted reader. For the exact evolution of the code the off-block part between any two different packets has norm at most $2\sum_{l\le k}d_l$ by replacing the two isometries. Thus a proposed incompatible sharp pointer effect with larger off-block matrix element cannot be read to arbitrarily high accuracy there. In particular on two one-dimensional packets the projector onto their equal superposition has matrix element $1/2$, so any such attempted readout has operator-norm error at least $1/2-2\sum d_l$. This is a stability and exclusion test within a chosen factorization. It does not impose uniqueness on all other splittings.

## Example and limitations

Let the system be a cyclic register of size $M\ge4$ with macroscopically distinct grid positions $j/M$ on a unit circle. Use its cosine and sine as the two observables, with classical flow uniform rotation through $2\pi/M$ per unit time. In each step add the present position modulo $M$ into every member of a fresh bank and advance position by one. A clock register initialized at zero selects the bank and advances modulo $N+1$. In the last clock sector omit writing. This is one fixed permutation unitary on the full finite tensor product, even on nonblank inputs, and the spectral logarithm gives a time-independent Hermitian generator. At integer times the restriction of its powers to the blank code gives the isometries above with zero defects and zero width. Each bank decodes the initial position by subtracting its writing offset. Choose a pure superposition of separated initial positions and a duration spanning appreciable rotation. This verifies the sampled version. No continuous interpolation claim is needed for this example.

Append a decoupled register in a pure stationary state. Taking that register alone as the system scores perfect persistence of purity but fails the separated initial weight and monitored motion tests. Conversely the moving register can have a very mixed unconditional state while being perfectly predictable on each recorded branch. A scalar Hamiltonian on the whole region cannot pass the exact moving-packet test. More generally any unitary preserving $H$ and the initial vector transports every certificate to an equally good one when all structural constraints are transported as well. This identifies the residual ambiguity in a selection based only on dynamics and state.
