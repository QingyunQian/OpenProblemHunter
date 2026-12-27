# A thermal Clifford obstruction for short gates on the three-dimensional multiscale memory

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result

Consider a fixed number of copies of the original BDL code in [Balasubramanian, Davydova and Lin, Sections 3–5](https://arxiv.org/pdf/2605.10943) with the large fixed scale of Section 3.4, storing a fixed number of logical qubits. Use their syndrome decoder, with a fixed choice of its local tables, and unit cost per violated check. The blocks can be superposed at bounded density. The logical dimension $D$ is fixed. Write $n$ for the total number of data spins.

There exist constants $\kappa,\xi>0$ with this property. A physical operation from these blocks back to the same codes may use a unitary dilation $U$ with any independent ancillary input and discarded outputs. Require $U$ and $U^\dagger$ to carry the support of each operator into its $n^\kappa$ neighborhood in the common physical geometry. This includes local circuits of sufficiently small power-law depth, allowing arbitrary gates and intermediate changes of code. The input is the decoded logical state tensored in the decoder frame with a classical distribution on legal syndromes independent of the input. This includes the BDL thermal encoding.

Suppose the decoded channel approaches a fixed unitary $V$ in entanglement fidelity and the output syndrome distribution $q$ on a maximally mixed logical input satisfies
$$
 D_{\rm KL}(q\Vert\pi_\beta)=o(n^\xi)
$$
at sufficiently large fixed inverse temperature, with $\pi_\beta$ the BDL Gibbs syndrome law. **Then $V$ is Clifford.** The conclusion also holds with just $\|q-\pi_\beta\|_{\rm TV}=o(1)$. Output syndrome coherences are allowed. In particular if a non-Clifford gate is realized accurately at this spread, readout must place order-one probability on an explicitly defined event of stretched-exponentially small thermal probability. The relative entropy constraint follows for example from the same bound on the physical relative entropy to Gibbs by a syndrome measurement.

This is a partial obstruction for [PC-2936](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2936). It covers coherent gates and channels with the specified local dilation. A long switching protocol, one that leaves this thermal regime, an arbitrary continuous-time bath lacking such a dilation, and other memory architectures are outside the result.

## 1. Geometric and decoder scales

Here and below polynomial exponents can be very small. Only strict inequalities in their choice matter.

### A subcubic count

In the BDL embedding any ball of radius $R\ge1$ contains $O(R^d)$ active sites for a fixed $d<3$. Here are the details, also useful in comparing bulk phases. Let $\lambda$ be the magnification per step and $\ell$ the subdivision parameter. For $\alpha=1000$, $\lambda$ about $5.4\cdot10^{24}$ and $\ell$ the smallest odd integer above $2001\lambda$ one has $M=10^4\ell^2<\lambda^3$. See BDL Sections 3.2–3.4, in particular Lemma 3.15 and (112)–(115).

In an X replacement, an old Z vertex yields two points. An old qubit gives a doubled subdivided star of at most seven edges with endpoint connections. An old X vertex has at most $7\cdot4$ incident squares. A square subdivided with $(\ell-1)/2$ intervals per side has $\ell^2$ cells counting all dimensions. Doubling and attaching cylinders along all four edges costs at most $2\ell^2+12\ell$ per square. The dual replacement exchanges types. Thus at most $M$ descendants per vertex per step suffice, using the local complexes in BDL (59)–(72). Each child is within $O(\lambda)$ of its magnified parent by the bounded perturbation and interpolation in (55)–(56). After $j$ steps that displacement is $O(\lambda^j)$. Go back $\lfloor\log_\lambda R\rfloor$ levels, capped at the fixed seed. At most a constant number of ancestors are possible by bounded density at that level, since their positions are in a ball of bounded radius, or in the seed. This gives $d=\log_\lambda M$.

### Growing distance and local histories

We use the following properties from BDL Definition 4.3, Theorems 4.6–4.7 and Section 5. In each CSS sector each step computes a coarse syndrome and local correction from bounded neighborhoods. The syndrome weight does not grow and drops by at least a factor of two in every pair of steps. Corrections are lifted linearly to the physical level. Choose zero corrections on zero input. For an empty coarsened syndrome at level 2 the syndrome is stable against each single-site flip by BDL Lemma 5.2. A Pauli word of weight less than $2^{k-1}/\Delta$ at level $2k$, with $\Delta$ bounding the number of incident checks, has this property at every prefix by the weight reduction. Taking the two CSS sectors separately shows that if the word commutes with all checks it is logically trivial. Thus the distance is at least $n^\zeta$ for some $\zeta>0$ and sufficiently large $n$, since $n=O(M^{2k})$.

Number steps from the physical layer upwards, starting at height zero. Let $E_j$ be the event that at least one sector is still nonempty at height $j$, below the terminal levels. At sufficiently low fixed temperature,
$$
 \pi_\beta(E_j)\le C n^{C}\exp(-c\,2^{\lfloor j/2\rfloor}).                  \tag{1}
$$
For clarity, this moving-height estimate follows from a history version of BDL's witness counting. Related history constructions appear in [Wang's thermal encoding work](https://zenodo.org/records/25305849) and [our earlier thermal writing analysis](https://github.com/QingyunQian/OpenProblemHunter/blob/168541acdc74d29f23277c114adfffd44a4ab6b3/problems/PC-002935/proof.md).

Record all the syndrome bits at all heights. Use the local tables as Boolean functions, extending arbitrarily on forbidden local patterns, and test both their input-output consistency and the local lift identities relating a finer syndrome to the lifted coarse syndrome plus the syndrome of the correction. Include the bounded terminal legality test. These tests characterize legal histories. Indeed a legal terminal syndrome lifts successively to a legal physical syndrome by the identities and the chain or cochain maps. Determinism recovers the same record starting at the physical layer. For each test join all bits it reads in a clique, substituting the local tables for any correction bits. This graph has bounded degree because the read sets and fanouts per step are bounded, and has polynomially many vertices. All tests allow all-zero inputs.

Each connected component of occupied bits can be kept alone or deleted, since each test reads occupied bits from at most one component. Thus any component meeting height $j$ has physical weight $w\ge2^{\lfloor j/2\rfloor}$ and total size at most $4w$ by applying weight reduction to the isolated legal history. There are at most $n^{O(1)} C_1^w$ such components of weight $w$, by walking a spanning tree. For a specified component deletion is injective and reduces the energy by $w$. This gives (1) by a geometric sum and a union over sectors. No independent-check approximation is involved.

### A local proxy for a decoded Pauli

Let $Q$ be any bare Pauli representative of a logical Pauli $Q_L$. In the decoder frame the exact logical observable $\widehat Q$ is $Q$ times a sign depending on the syndrome, namely the commutation sign with the correction $R_s$. Let $Q_j$ instead use only the corrections in the first $j$ steps, lifted to the physical layer. Outside $E_j$ the omitted corrections vanish. Thus $\widehat Q=Q_j$ there. On every sector $Q_j$ is a sign times $Q$, and it is a Hermitian involution.

The sign is a product over sites of $Q$ of local commutation signs, each a function of physical check outcomes within $O(\lambda^j)$ of that site. Indeed a dependence path up and back through the local coarse maps and lifts travels $O(\lambda^a)$ at height $a$ by the displacement estimate, a geometric sum. Each sign gives a diagonal unitary in the check algebra. They all commute. Conjugating any operator by their product needs only those factors meeting its **initial** support, since the others commute through the product and cancel. Therefore $Q_j$ has support in an $O(\lambda^j)$ neighborhood of $Q$ and conjugation spread $O(\lambda^j)$. This proxy is used for the proof only. It is not applied during the gate.

## 2. Three correctable pieces at positive spread

Take $h=n^a$ with $3a<\zeta$ and choose $0<b<a(3-d)/3$. Write $w=n^b$. There is a partition into three sets $A,B,C$ such that the $w$-neighborhood of each on the data is a union of sets of diameter $O(h)$ separated by more than the check range. Each piece is correctable, including the union. Indeed each component has fewer than the distance in spins by bounded density. No check touches two components, so every centralizing Pauli supported there splits into individually centralizing components, all trivial. The Pauli expansion then gives scalar compression for every supported operator. The same holds in each fixed syndrome by Pauli translation.

To see the partition, start with a cubic grid of pitch $h$. In a ball of radius $h/100$ about any vertex, there is a point at distance at least $10^5w$ from all data sites. The forbidden volume is $O(h^d w^3)=o(h^3)$ by the local count, with constants absorbing any fixed number of blocks. Move each vertex to such a point by an ambient map with uniformly bounded distortion in both directions. For example use the displacement times a bump decreasing linearly from one to zero over radius $h/5$. The supports are disjoint and the displacement field has Lipschitz constant below $1/2$, so both distortion factors are at most two.

Use the following rule in the original coordinates of the pulled-back sites. Let the three distances to the nearest coordinate grid planes, one per axis, be sorted in increasing order. Assign to $A$ if the smallest exceeds $10w$. Of the remaining sites assign to $B$ if the second exceeds $100w$, and to $C$ otherwise. The largest always exceeds $1000w$ by the vertex clearance. The $A$ pieces are separate cube interiors. The $B$ pieces follow individual faces away from their rims. The $C$ pieces follow individual edges away from their endpoints. Distinct pieces within a color are at distance at least $20w$ before distortion, by comparing coordinates across a plane or changing the nearest plane or edge direction. This gives the claimed separation even after thickening. Ancillas need no partition, as explained below.

Choose $\kappa>0$ small enough that $n^\kappa=o(w)$ and set $j=\lfloor c_0\log n\rfloor$ with $c_0>0$ small enough that $\lambda^j=o(w)$ and $j<2k-2$. Then (1) gives $\pi_\beta(E_j)\le\exp(-c' n^\xi)$ for some fixed $\xi>0$.

## 3. A compressed commutator

Use the stabilizer cleaning lemma as in [Bravyi and König](https://arxiv.org/abs/1206.1609). In binary symplectic language, if a logical representative cannot be cleaned off a set by adding checks, a linear functional on the restricted Paulis annihilates the checks but detects the representative. It would give a supported logical, contradicting correctability.

Clean a physical input Pauli $P$ for $P_L$ off the $w$-neighborhood of $A$, and a physical output Pauli $Q$ for $Q_L$ off the $w$-neighborhood of $B$. Set
$$
 T=U^\dagger (Q_j\otimes I)U,\qquad K=T P T^\dagger P^\dagger.
$$
The support of $T$ misses $B$, and its conjugation spread is $o(w)$. Because $P$ is a product, $K$ is supported inside the support of $T$. It is also supported within $o(w)$ of $P$. Thus its **data** support lies in $C$. The ancilla part may be arbitrary. Purify the independent ancillary input using extra registers on which the dilation acts trivially. Write $J_s$ for the input isometry at fixed syndrome $s$, including these fixed ancillas. Taking the ancilla matrix element first gives
$$
 J_s^\dagger K J_s=\alpha_s I_D.                                          \tag{2}
$$
This is why the ancillas need not share the sparse geometry. No restriction on the intermediate syndrome history was used.

## 4. Error and thermal cost

Let $\delta$ be one minus the overlap of the decoded Choi state with that of $V$, using normalized states. Let $e=q(E_j)$. Both quantities are affine in the initial syndrome probabilities. Fix one $s$ with $\delta_s+e_s\le\delta+e$. Choose the sign of $P$ so $P J_s=J_s P_L$.

Write the output in the complete decoder frame, keeping the syndrome register and all dilation outputs. For a maximally entangled logical input, projecting the joint output onto the ideal Choi vector leaves an environment vector of norm $\sqrt{1-\delta_s}$. Normalizing it gives a product approximation with vector error at most $\sqrt{2\delta_s}$, also valid with an arbitrary unit vector if the projection vanishes. The operator norm of the difference of the two input isometries is at most their Hilbert–Schmidt distance, at most $\sqrt{2D\delta_s}$. For the exact decoded observable this product approximation intertwines $Q_L$ with $V^\dagger Q_L V$. Replacing that observable by $Q_j$ incurs at most $2\sqrt{D e_s}$ additional operator error, since they agree on the good sectors and the bad-output projection of $U J_s$ has Hilbert–Schmidt norm $\sqrt{D e_s}$. Consequently, writing $R=V^\dagger Q_L V$,
$$
 \|T J_s-J_s R\|\le 2\sqrt{2D\delta_s}+2\sqrt{D e_s}.
$$
Both $T$ and $R$ are involutions, so substituting twice into (2) gives
$$
 \min_{\alpha\in\mathbb C}\| R P_L R^\dagger P_L^\dagger-\alpha I\|
 \le 4\sqrt{3D(\delta+e)}.                                                 \tag{3}
$$
If the left side vanishes for all pairs, every $V^\dagger Q_L V$ is a joint eigenoperator for conjugation by all Paulis. The joint eigenspaces are the individual Pauli lines. This is exactly the Clifford condition. For a single-qubit phase gate $\operatorname{diag}(1,e^{i\pi/4})$ and $P_L=Q_L=X$, the commutator is traceless with antipodal eigenvalues, so $\delta+e\ge1/96$.

Finally, binary coarse-graining of relative entropy gives
$$
 D_{\rm KL}(q\Vert\pi_\beta)\ge e\ln(1/\pi_\beta(E_j))-\ln2 .
$$
Thus a fixed non-Clifford gate and vanishing $\delta$ force $e$ bounded below and relative entropy $\Omega(n^\xi)$. A TV-small change of the thermal distribution would also give $e=o(1)$, proving both assertions.

The argument uses the equilibrium *output* condition only at this last step. It does not imply that a general externally controlled gate must have a small output relative entropy. In particular it leaves open longer gates, different decoders or codes, and general dissipative switches with no short dilation.
