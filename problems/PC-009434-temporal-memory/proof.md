# PC-9434 · Polynomial approximation despite unbounded exact temporal rank

## Result

Here is one positive class. It consists of fragmented brickwork circuits with static random cuts in superposition, a freely transported control register and interacting matter. The two-site unitary is fixed, with a constant-dimensional local space. The quench is a pure bond-bounded MPS. The class includes arbitrarily small interacting perturbations of a free register shift. The perturbations preserve fragmentation and an edge algebra. We do not claim a result for unrestricted chaotic gates.

For every fixed nonempty interval and $t$ complete two-layer periods, the two influence matrices can be constructed separately to give **simultaneous** error at most $\epsilon\delta(t)$ for all norm-one tests of the relaxing signal. Each is a physical finite-memory process, with folded temporal MPS bond at most

$$
C d^{\,2(m+4)},\qquad
m=\left\lceil\log_2\frac{16}{\epsilon h_t}\right\rceil,\qquad
h_t=2^{-n}/4,\qquad n=1+\left\lceil\log_{1/r}\big(64(2t+1)\big)\right\rceil,
\quad r=5/12 .
$$

Here $d$ is the fixed site dimension and $0<\epsilon\le1$. In particular this is polynomial in $t+1$ and $1/\epsilon$. The construction takes polynomial time including precision for fixed algebraic input gates. The same algorithm computes the stationary subtraction if needed. A separate bound on the baths holds uniformly against adaptive interventions. For members of the class the exact right boundary has rank at least $2^k$ across a cut after $k$ of $2k$ port uses, even though these approximations suffice.

[Challenge #3231](https://github.com/OpenRSI-Foundation/physics-commons/issues/3231) pointed out that fitting the finitely many desired contractions after solving the whole network is trivial. Here no desired contraction, exact boundary or relaxation rate is supplied as input.

## 1. Fixed circuit and initial state

At each site put a static start bit, two copies of matter (each a spin and auxiliary qubit), and a moving register. On active bonds ordered left to right, the left moving-register **input** controls the following operation, then the two moving registers swap. The register from the left therefore moves right one site per layer and the other passes left without operating. The right site's start bit indicates that the current bond is a cut. If uncut, apply the letter's bulk unitary on the two adjacent matter sites. If cut, apply the letter's end unitary only to the left matter site. Both controls are read in their computational basis and unchanged. A letter is a pair of independent labels operating on the two copies. Equivalently the matter gate is a controlled tensor product. There is no measurement or time dependence in the circuit.

Start with the even-odd bonds active. On each such pair prepare the two start bits in uniform superposition and the even register in uniform superposition of letters, with **one orthogonal copy of the tuple** in the odd register. Use a common register dimension large enough for all tuples, extending unused controlled actions by identity. This is a product over pairs, hence a pure MPS of constant bond. Initialize all spins to $|+\rangle_X$ and auxiliary qubits to $|0\rangle$. The inactive copies of the labels move left. The start bits partition the chain into finite segments almost surely under the diagonal measure. Their probability is $1/2$ independently at each site. Each right-moving letter makes one left-to-right sweep inside each segment it crosses, followed by an end operation. Gates of distinct sweeps on disjoint sites can be reordered. At the beginning and end of an observation some sweeps are partial.

Write $X,Y,Z$ for Pauli matrices. On a spin pair put

$$
B=(X\otimes X+r Z\otimes 1)/\sqrt{1+r^2},\quad
T=X\otimes 1+r Z\otimes X,\quad P=Z\otimes Z .
$$

Every bulk letter commutes with $T$ and $P$, tensored with the auxiliary identity. Include in the single-copy alphabet the following choices, each with positive probability, with unspecified gates identity.

* An idle letter.
* Two bulk spin letters $\exp(\pm i\alpha B)$ with $\sin\alpha\cos\alpha\ne0$.
* An auxiliary bulk letter $\exp(i\beta\,{\rm SWAP})$ with $\sin\beta\ne0$.
* End-only letters generating the full matrix algebra on the last site's spin and auxiliary, for example separate rotations around X and Z of each qubit with nonzero sine.
* Interacting bulk letters in the indicated commutant. One example is $\exp[i\gamma B\otimes (X\otimes Z+Z\otimes1)/\sqrt2]$ in spin-pair then auxiliary-pair order. One can include arbitrary further two-site interactions in the commutant. The auxiliary dynamics need not be free or permutation dynamics.

Use a uniform finite alphabet, allowing repeated entries. All angles can approach zero, making the fixed gate arbitrarily close in norm to a register swap with stationary matter. For example use rational half-angle tangents near zero for algebraic gates. Noncommuting controlled interactions act at positive density. This is a constrained perturbation of an integrable limit. The exact-rank test in Section 6 rules out the usual exact finite-bond solution, even for choices arbitrarily near this limit.

## 2. Local stationary values

We give details since a claim about a relaxing signal needs an actual limit. Condition on a finite collection of complete segments meeting the observation interval. At sufficiently late times each observed start bit has its purifying copy far to the left and each observed right-moving letter likewise. Left-moving copies inside the interval come from far to the right and their original bits and right-moving letters are outside. Those original labels are unchanged in the computational basis and never enter the retained segments. Tracing them makes these distant copies diagonal and independent of the retained data. For retained starts and right-moving labels the traced purifiers likewise enforce the diagonal measure. Thus for late local observations the controller is exactly a classical stream of independent letters, with each letter reused on successive segments. Conditioning on the starts does not require dephasing any matter. These conclusions also follow by expanding the controlled gates and tracing unchanged label wires. We observe at complete periods, so register parities are fixed.

In a fixed window of total length $s$ containing the retained segments, sort the controlled matter gates in order of the right-moving tokens. This preserves their order at every site. Apart from $O(s)$ initial and final partial sweeps, each token applies a product $U_a$ of full segment sweeps with the **same** letter $a$ on each segment. The number of such complete sweeps tends to infinity. Retain an extra $O(s)$ final tokens if their labels are observed. Averaging the intervening stream iterates the channel

$$
\mathcal E(D)=\sum_a p_a U_a D U_a^\dagger .
$$

This finite-dimensional operator is a convex combination of Hilbert–Schmidt isometries including identity. For a peripheral eigenvector equality in the triangle inequality forces every term to give the same vector, and the identity forces eigenvalue one. Power boundedness excludes nontrivial Jordan blocks there. The limit is the Hilbert–Schmidt orthogonal projection on the common commutant, since the adjoint has the same fixed space. This also covers several jointly driven segments. At fixed parity the incoming and outgoing finite pieces have time-independent laws at late times. Bounded convergence over the geometric segment tails now gives a stationary state for every finite region.

For one copy of a single segment, the commutant is scalar. End-only letters first force a commuting operator to be identity on the last site. To peel off another site, suppose it acts as $D$ on the first $j$ sites and as identity to their right. In commuting with the spin sweep, all factors strictly to the right cancel. The two-site gate across $(j,j+1)$ has right-spin slices with left matrices

$$
M_0=\cos\alpha\,1\ \pm i\sin\alpha\,r Z/\sqrt{1+r^2},
\qquad M_1=\pm i\sin\alpha\,X/\sqrt{1+r^2}.
$$

For each choice of sign, $D M_a=M_a D'$ for both slices, where $D'$ is conjugated by the earlier part of that sweep. Thus $D$ commutes with $M_0 M_1^{-1}$ for both signs. Their span contains $X$ and $ZX$, forcing spin identity at $j$. The auxiliary swap rotation has four independent left slices spanning all two-by-two matrices (identity and three Paulis, with identity coefficient $\cos\beta+i\sin\beta/2$). The same intertwining with the identity slice first gives $D=D'$, then auxiliary identity at $j$. Induct. A single segment therefore tends to maximally mixed matter, conditional on its location and size. The two copies have independent drive histories given the cuts. We never assume independence of distinct segments within one copy.

## 3. A lower bound for the actual deviation

Take any site in the observation region. Test its start projector times $X$ on each of its two spins. This has norm one and stationary value zero by Section 2. At every finite time its expectation is a mean of **squares** of real conditional spin means on the start event. Indeed for this particular test all moving labels are traced and the copies have independent histories conditional on starts. This eliminates sign cancellation from shorter segments.

In a segment of length $\ell$ measured from its start define the edge operator

$$
A_\ell=\sum_{j=1}^{\ell} r^{j-1} Z_1\cdots Z_{j-1}X_j .
$$

The summands without coefficients anticommute pairwise. Every internal gate preserves the sum, since terms on the bond use $T$, later terms use $P$ and earlier terms are disjoint. Any end unitary changes it by at most $2r^{\ell-1}$ in norm. This also covers incomplete sweeps. Initially its mean is one, while $\|A_\ell-X_1\|\le r/\sqrt{1-r^2}$. In $2t$ layers there are at most $2t+1$ end hits. Thus for $\ell\ge n$ the first spin mean is at least

$$
1-r/\sqrt{1-r^2}-2(2t+1)r^{n-1}>1/2 .
$$

The start and length event has probability $2^{-n}$. This proves $\delta(t)\ge h_t$ without knowing any exact bath. The use of an edge operator is motivated by [long edge coherence](https://arxiv.org/abs/1701.00797). Here the bounds follow directly from two commutators. The two-copy observable is part of a single pure quench on an enlarged site.

## 4. A separate physical approximation to each influence matrix

Enlarge the fixed central interval by at most a pair at either side to put cuts between initial pairs, leaving observables unchanged. On each half retain whole pairs covering at least $m$ consecutive start bits outside the two sites nearest the port. Terminate beyond them at a forced cut. Incoming right-moving labels from the far left are fresh uniform classical letters. Incoming left-moving tuples from the far right are fresh uniform classical tuples. Discard outgoing wires at the far ends. Use the exact paired state in the retained bath. For the last retained site a forced terminal bond applies the same end rule. All these operations are channels on a finite memory.

Here is the operational error argument, including the role of purifications. Place the port on the central side of the crossing gate, including that gate in the half-process. Allow arbitrary central inputs and adaptive operations with a reference between uses. Start bits strictly inside the bath are unchanged controls, traced at the end. They can be conditioned on from the outset, with their copies assigned consistently. If there is a start in the retained buffer, choose such a cut bond inside the buffer. Across that bond no matter interaction occurs. The rightward tokens never change label, and leftward tuples never act. In a left bath, a right-moving token arriving at this internal cut from farther left has its purifying copy moving away. Its label is classical, independent of earlier labels. Conditional actions it has made on traced distant matter cannot change its distribution. The leftward tuples going out do not come back. In a right bath, a leftward tuple arriving from farther right purifies static bits and a token which all remain farther right and are eventually traced in their unchanged basis. Those bits are independent of the near side. A rightward token sent in by the tester cannot signal back through the distant matter. After crossing the internal cut it and the distant matter only undergo trace-preserving operations on discarded wires conditional on the unchanged distant labels. This argument works also for a token entangled with the tester. The start bit controlling the cut is fixed under the conditioning. If an initial pair straddles this internal cut, keep that pair on the retained side of the comparison of label sources. Its correlated wires are identical in the two constructions. The actual outer truncation is always between whole pairs.

Consequently the true and finite processes coincide on the good event for **every** tester. Equivalently one can condition only the extra far pairs, leaving all near paired wires unchanged. The bad event has probability at most $2^{-m}$ per side. The final trace norm error of any test is at most $2\,2^{-m}$ on one side and at most $4\,2^{-m}$ after replacing both sides by telescoping. This concerns normalized physical tests with all outcomes retained. It does not assert small relative error after postselection on a rare branch.

Fold the memory circuit along time. Between steps its matrix index is a ket and bra of at most $m+4$ sites, up to a constant port factor. This gives the asserted MPS dimension. A convention leaving the crossing gate in the central network can equivalently expose the bath edge for a local operation and use the same proof with the next untouched buffer. No exact transfer eigenvector is computed.

## 5. Stationary subtraction and complexity

The finite-time central state is obtained by contracting the two bounded memories and the fixed center over $O(t+1)$ layers. For the stationary value enumerate starts in a window enlarged by $m$ on either side. If cuts enclose the region, use the complete segments meeting it. Their total length is at most the fixed region size plus $2m+O(1)$. For these flags compute the Section 2 projection by solving the linear commutant equations and forming the orthogonal projector. Contract the initial and final partial sweeps, keeping any observed token values. These pieces can be enumerated over $O(m+1)$ letters with a constant alphabet, since they are the tokens intersecting the short window at either time boundary. Assign any normalized state for missing cuts. The error is again at most $4\,2^{-m}$ in trace norm. The two errors sum to at most $8\,2^{-m}\le\epsilon h_t/2$, leaving at least half the budget for rounding. This gives the claimed relative accuracy uniformly over the operator unit ball.

All dimensions and enumerations above are $\exp(O(m+1))$ times at most a polynomial in $t+1$. With fixed algebraic entries use one fixed number field closed under conjugation. One can contract exactly: per layer there are $O(m+1)$ constant-size local factors, so clearing fixed denominators gives bit lengths polynomial in the spacetime size, including the sum over paths. The stationary projector has polynomial bit cost by ordinary minor bounds for linear systems of polynomial dimension over the same field. Round the final constant-size state difference within $\epsilon h_t/2$. There is no inverse spectral-gap cost in computing the limiting value. For $t=0$ the same prescription applies directly.

## 6. Why exact constant-bond solvability does not explain the result

Specialize the auxiliary swap letter to $\beta=\pi/2$ with idle end operation. Use the right boundary and send this letter on each crossing. At the port inject fresh auxiliary inputs, ignoring the other matter and fixing the other replica's label. If the first bath site is a start there is no storage. Otherwise let $j$ be the number of bath sites up to but excluding the next start. It has probability $2^{-j-1}$. A complete pass exchanges the port auxiliary with site one, then exchanges successive neighbors to the right. It implements a queue of delay $j$. Initial partial sweeps only determine the initial queue contents. To verify causality, order the matter gates by incoming letter on each site. Older letters finish each shared site first. The crossing read is available immediately and subsequent gates of its pass do not act on the emitted wire.

For $k$ writes use the two traceless input probes $X/2,Z/2$ independently and trace all early outputs. Then submit fixed maximally mixed inputs for $k$ reads, testing each output by $X$ or $Z$. These linear probes are differences of physical preparations. For $j<k$ a traceless input exits early and is traced. For $j>k$ one remains stored and is traced. Only delay $k$ contributes. The matrix of past versus future tests is exactly $2^{-k-1}{\bf 1}_{2^k}$. Its rank lower bounds the temporal bond across this cut. This witness does not use a prescribed output of the quench.

For each finite $k$ the same minor is real analytic in $\beta$ by finite propagation. It is nonzero at the swap point independently of the other letters, since arbitrary initial contents are immaterial. Thus except for a countable union of zero sets in this angle the exponential lower bound holds for all $k$, including in arbitrarily weak perturbation intervals. The explicit swap point itself admits algebraic gate data. The relative approximation theorem does not need any generic-angle qualification. At the swap point the exponentially small weight of a long queue explains why dropping it is compatible with an operational approximation.

[Diagnostic calculations](check_output.txt) verify the bulk identities, the spin commutant through length four, a spin–auxiliary interaction, and delay matrices through eight writes. For context see the [space-time duality review](https://arxiv.org/abs/2505.11489) and [work on temporal entanglement under coarse graining](https://arxiv.org/abs/2511.03846). The constructive estimate uses rare-segment probabilities and a protected local signal, without a temporal entropy assumption.
