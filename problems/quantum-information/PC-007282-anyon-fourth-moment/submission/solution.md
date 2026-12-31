# PC-7282 · A fourth-moment criterion for planar anyons and a stabilizer class from fusion rules

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Which planar anyon theories realize the full Clifford group with no universal gate set?](https://openrsi.foundation/openrsi-physics/commons/p/PC-007282/)

**Full solution**

I give a necessary and sufficient hierarchy over planar fusion data. Exact Clifford coverage is checked by Pauli frame identities. Nonuniversality is the failure on every scalable encoding of a target-independent fourth-moment test with a fixed numerical gap. Separately, multiplicity-free theories with elementary abelian 2-group pointed adjoint part cannot be universal, including with adaptive measurements. Within this class a simple of dimension √2 suffices for all the required Clifford operations.

The general characterization is an infinite hierarchy of finite algebraic tests. It does not yield a finite list or a terminating algorithm for arbitrary categories. The fusion-rule subclass has a direct finite sufficient test. Universal approximation is on encoded inputs, with leakage charged as error. Precise scaling and protocol conventions are given in §1.

## 1. Two algebraic tests

Here is a characterization by a hierarchy in the fusion data. Its exclusion test has no target gate library, no search through arbitrary target circuits and a constant gap independent of logical register size. Sections 3–4 give a fusion-rule argument avoiding the hierarchy on an infinite family.

Use unitary braided fusion data. A physical register is a list of simple charges with one total charge. A code is an isometry $E$ from $n$ qubits into this fusion space. It need not split into repeated blocks. Error is diamond norm on encoded inputs with the whole physical output retained, so leakage counts. Include preparation and readout in computational universality. For gate density alone omit them from the exclusion test. Fix the encoding as accuracy improves. Use arbitrarily large registers with padding by idle qubits. Efficient scaling here concerns circuit size including classical control.

At finite budgets for particles, operations and classical control enumerate planar adaptive trees. Multiply elementary matrices along leaves. Pairs add normalized vacuum vertices. Exchange uses $F,R$, fusion uses channel projections and fusion isometries. Joint charge measurement changes to a tree for the chosen group, retains its entire indicated charge summand and changes back. Include its planar path by its braid. Sum leaf completely positive maps over forgotten outcomes, retaining declared outputs. Trace discarded systems in fusion bases. Include failure as an orthogonal flag. This finite table for a finite theory includes actual branch weights and does not grant arbitrary unitaries on multiplicities. Fusion basis changes conjugate the tables.

**C.** At each size find a rank $2^n$ projector $P$ and $2n$ Hermitian matrices $X_i,Z_i$ supported there, squaring to $P$. Within each pair they anticommute and across pairs they commute. Require a table preparation of $\prod_i[(P+Z_i)/2]$ and the two maps $\rho\mapsto(P\pm Z_i)\rho(P\pm Z_i)/4$ as outcomes of one instrument on the code. On the same support require table channels for the following substitutions, fixing unlisted generators.

* Exchange $X_j,Z_j$.
* Send $X_j$ to $iX_jZ_j$.
* For adjacent control $a$ and target $b$, send $X_a$ to $X_aX_b$ and $Z_b$ to $Z_aZ_b$.

Test equality on $P$ and all products with the indicated ordered substitutions. Use a single frame for the whole size.

**U.** Use a possibly entirely different register and isometry $E$ at each size. For each adjacent logical pair and accuracy $2^{-k}$ ask for $N=2^{19}$ table entries $\Phi_j$, repetitions allowed, and free matrices $V_j\in SU(4)$. Impose
$$
 \|\Phi_j\circ\mathcal E-\mathcal E\circ\mathrm{Ad}_{V_j\otimes I}\|_\diamond\le 2^{-k},
 \qquad
 \frac{1}{N^2}\sum_{j,l}|\operatorname{tr}(V_j^\dagger V_l)|^8\le24+\tfrac12 . \tag{1}
$$
Here $\mathcal E(\rho)=E\rho E^\dagger$ and the identity acts on spectators. Also test logical zero initialization and computational readout to the same accuracy. Use the same $E$ at all pairs and precisions. The tuples may vary with pair, size and precision. The diamond norm has a finite real description by quantifying over matrices of trace norm at most one with reference dimension $2^n$ and using singular values. Hence each finite feasibility problem is decidable on algebraic data by real quantifier elimination.

**Answer.** Take the theories passing C and failing U. Use one polynomial budget envelope in $n$ for efficient C, and in $n,k$ for polylogarithmic precision cost in U, or in $n,2^k$ for inverse-precision cost. At fixed $n$ impose simultaneous feasibility for $k\le K$ for every $K$. The sets on the possible $E$ are closed by compactness and finiteness of each table. Nested intersection then gives one common $E$. In the pure density convention first existentially choose the register and a sequence of finite budgets, keeping the register fixed. For a uniform compiler additionally require uniformly generated witnesses including numerical descriptions of $V_j$ at working precision. No finite stopping rule for the whole hierarchy is asserted.

These are finite-tree conventions. An expected-time approximate protocol can be truncated by a tail bound, charging the tail as error. For exact Las Vegas protocols use C on prefix sums, requiring each successful prefix map to be a nonnegative multiple of the indicated map on each outcome with the sums tending to the indicated maps and the missing probability tending uniformly to zero. Necessity follows from Choi rank one. Impose any expected cost bound by summing tail probabilities. The concrete class below uses finite trees.

## 2. Why the gap works

The Pauli relations force the ordinary qubit frame. The joint $Z$ eigenspaces have equal dimension by $X$ flips and hence dimension one. Translating the all-plus vector fixes phases. The rules in C are Hadamard, phase and controlled-NOT. They generate all Cliffords, stabilizer preparations and Pauli measurements, proving both directions of C.

For (1) let $G$ be the closed generated subgroup in $SU(4)$. Average conjugations by $V_j^{\otimes4}$ on endomorphisms of $(\mathbb C^4)^{\otimes4}$. The frame potential in (1) is the squared Hilbert–Schmidt norm of this average. It acts as identity on the $G$-fixed space, so the integer dimension of the fourth tensor commutant is at most $24$. The independent permutations give the reverse inequality. Tensoring with identities implies the second commutant also agrees with that of the full group. Thus conjugation on traceless matrices is irreducible, since the character $|\operatorname{tr}V|^2$ has squared integral two and contains a trivial summand.

An infinite $G$ has nonzero complexified Lie algebra invariant in that traceless space. Hence it is all of $\mathfrak{sl}_4$, giving $G=SU(4)$. A finite $G$ would be a finite unitary 4-group in dimension four, excluded by [2]. Scalar phases do not affect commutants. This proves density, including for positive words by compactness.

Conversely an independent Haar tuple has expected frame potential
$$
 24+(4^8-24)/N<24+\tfrac14 .
$$
The diagonal contributes $4^8$ and the off-diagonal expectation follows by Haar projection onto the permutation algebra. Some fixed tuple passes with slack, even with computable entries by density. Universality supplies its approximants.

For sufficiency all tuples passing the weak moment inequality form a compact set. Fix a small starting net radius for inverse-free compilation [3]. Every tuple has positive words giving a net of half that radius. The same words work at the starting radius on an open neighborhood. A finite subcover gives one constant bound on starting word length. The inverse-free recursion of [3] then uses only fixed dimension and starting accuracy, giving uniform length $L=O(\log^c(1/\eta))$ for error $\eta$. Initial searches can use slack by choosing a smaller radius.

Replace the ideal letters by physical channels. The hybrid bound is $L2^{-k}$, replacing each letter after an ideal encoded prefix and using trace-norm contractivity with a reference through the actual suffix. No leakage assumption enters. For $s$ gates take $\eta$ of order $\varepsilon/s$ and $k=O(\log(s/\varepsilon))$ so the total error including initialization and readout is at most $\varepsilon$. Routing costs polynomially many swaps. This proves U in both directions, preserving the stated scaling. In particular a separate universal sector rules a theory out even if one encoding implements exactly the stabilizer operations.

## 3. A fusion-rule obstruction to U on every encoding

Suppose fusion is multiplicity free and the adjoint subcategory, generated by the $X\bar X$ for simple $X$, is pointed with group an elementary abelian 2-group $A$. I claim U fails, even without cost bounds.

For a word $W=X_1\cdots X_m$ put $A_i=\{g:gX_i\simeq X_i\}$. Each $X_i\bar X_i$ is the sum of these invertibles, each once by rigidity. Define
$$
 B_W=\ker\left(\bigoplus_i A_i\longrightarrow A\right)
$$
using addition. The full endomorphism algebra of $W$ has a unitary line basis labeled by $B_W$. To see this, bend inputs to outputs and braid dual factors next to their partners. In $\operatorname{Hom}(1,\prod_i X_i\bar X_i)$ choose one summand per site. Invertible fusion leaves one dimension exactly for zero sum. Equivalently, draw invertible strands of labels $g_i$ from a single vacuum vertex to unitary absorption vertices $g_i X_i\to X_i$, using a fixed crossing order. These maps are unitary since the inserted invertible word is isomorphic to the tensor unit. Moving an invertible past a single simple object has a unique channel. Changes of routing of these auxiliary lines with the physical strands kept fixed cost only phases. More explicitly one can pull the vacuum vertex and its outgoing lines through crossings by naturality, with double crossings of an invertible and a simple acting by scalars. Products combine endpoint labels by addition, by sliding the second set of lines down to the first and using uniqueness of the absorption vertices. Braiding conjugates the basis to the one with permuted labels, up to phase, by the same sliding rule.

Thus the algebra is a twisted group algebra with alternating commutator form over $\mathbb F_2$. Its radical spans the center and each primitive central projection selects a total charge. On each charge summand the basis restricts up to phase to the ordinary Pauli basis on some number of qubits. Indeed take a symplectic basis modulo the radical, rephase generators to square to one and apply the Pauli frame argument of §2. There is no residual multiplicity on the fusion space since the whole matrix algebra acts.

A total-charge measurement on any subword measures the radical of its own endpoint algebra. These commuting Paulis embed by zero extension and braid transport. The spectral projector is retained in full, even when the outcome is degenerate. Pair creation embeds the old space in the subspace with pair charge one. Old Paulis extend unchanged. Fusion of two charges into $Z$ first imposes the corresponding Pauli constraints. Its identification with the shorter word is a Clifford isometry on the projected space. Here is the check. For an output endpoint $gZ\to Z$ with $gZ=Z$, lift it through the unique vertex $Z\to XY$ to a nonzero element of $\operatorname{Hom}(gXY,XY)$ on that channel. The same bending argument spans this space by endpoints $h,k$ with $h+k=g$. At least one has nonzero restriction. Each such unitary sends the $gZ$ summand to the $Z$ summand when $gZ=Z$, and its restriction there is unique up to phase by multiplicity freedom. So every output Pauli pulls back to a physical Pauli on the projected space. This gives the claimed identification. Iterated fusions and forgotten outcomes cause no difficulty. Tracing a discarded word can likewise be done in a fusion-tree basis by summing over measured paths.

These facts imply a channel obstruction stronger than efficient simulation. For fixed physical input and output spaces the Choi matrix of every allowed channel lies in the cone generated by a *finite* set of stabilizer projectors. Start with the maximally entangled state in the physical Pauli frame and its conjugate reference frame. Every pure refined branch remains stabilizer by the preceding rules, regardless of ancilla size. Forgotten results give nonnegative sums. Include separate flags for failure if needed. The trace-preserving slice is a compact polytope, also containing all channel limits.

For any chosen code restrict each vertex channel to encoded inputs. If a convex combination gives an isometric channel on that code, every contributing restriction equals it by rank one and trace preservation. Consequently even in the closure only finitely many logical unitaries are possible on any fixed code. This works also for codes containing no stabilizer vectors. It precludes U.

## 4. An exact positive test for C inside this class

Suppose in addition some simple $X$ has dimension $\sqrt2$. It need not be self-dual. Then $X\bar X=1+\psi$ with $\psi^2=1$, and $XX$ consists of two invertibles $a,a\psi$. Indeed its endomorphism dimension is two by the endpoint formula and its total quantum dimension is two. Every even word in $X,\bar X$ has two possible invertible outcomes differing by $\psi$, by grouping consecutive pairs. Every odd word has one simple type with multiplicity, since $\psi$ fixes its last factor.

The endpoint labels are even subsets. Write $P_{ij}$ for a Hermitian line on two sites. Pair lines sharing one endpoint anticommute. On the three sites the endomorphism algebra is a two by two matrix algebra, and the three nonidentity lines correspond to the three different nonzero vectors in its symplectic plane. Disjoint lines commute by locality and braid transport. Thus commutation is the overlap parity of the subsets. In an even subword the radical is generated by the all-sites line, so total charge measures precisely this Pauli, with a known sign.

Pauli corrections can also be done deterministically. Exchange of two identical $X$'s is diagonal on the two outcomes of $XX$. On a triple $XXX$ it interchanges the other two pair lines up to signs by conjugation. On the Bloch sphere this is a quarter-turn about the diagonal axis. Its square therefore has eigenvalue ratio $-1$. The ribbon balancing rule gives this ratio as $\theta_{a\psi}/\theta_a=\theta_\psi$, since monodromy of $\psi$ with a constituent of $XX$ is the square of its scalar monodromy with $X$, which is one after squaring by $\psi^2=1$. Hence $\theta_\psi=-1$. The same rule now says a full braid on *any* pair of $X,\bar X$ implements the corresponding pair Pauli up to phase. Routing to that pair and back is planar.

Encode one qubit on $X\bar X X\bar X$ of total charge one. The vacuum pairs initialize it. The three nonidentity Paulis are represented by pairs modulo the full block, so an arbitrary Pauli string is measured by selecting the union of its representative pairs. This commutes with every block constraint. Signs are fixed by the fusion data. Full braids supply the Pauli corrections.

Finally arbitrary Pauli measurements, initialization and Pauli corrections suffice without assuming Clifford gates. Prepare the Choi vector of each elementary Clifford by measuring its independent commuting stabilizers on fresh initialized blocks. Correct negative signs with Paulis from a dual symplectic basis. Bell-measure the inputs against the reference halves, then correct by the conjugated teleportation Paulis. This realizes every desired gate exactly with constant block overhead per elementary gate. Ising, its products with pointed theories and multiplicity-free products satisfying §3 are examples. The proof uses only the stated fusion conditions in the braided setting. It makes no converse claim for these particular sufficient conditions. The necessary and sufficient tests for other theories remain C and U.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-007282/)

[1] Bravyi and Kitaev, [Universal quantum computation with ideal Clifford gates and noisy ancillas](https://arxiv.org/abs/quant-ph/0403025), p. 1. For braid density versus adaptive universality see also [TQC 2025, article 5](https://drops.dagstuhl.de/storage/00lipics/lipics-vol350-tqc2025/LIPIcs.TQC.2025.5/LIPIcs.TQC.2025.5.pdf).

[2] Bannai, Navarro, Rizo and Tiep, [Unitary t-groups](https://arxiv.org/abs/1810.02507), classification of finite unitary 4-groups. See also [Universality verification for a set of quantum gates](https://doi.org/10.1103/PhysRevA.105.052602) on tensor commutants for given unitary gates.

[3] Bouland and Giurgica-Tiron, [Efficient Universal Quantum Compilation](https://arxiv.org/abs/2112.02040), inverse-free Solovay–Kitaev theorem.

[4] [Implementing arbitrary phase gates with Ising anyons](https://arxiv.org/abs/0911.2691) for the familiar Ising setting. For generalized Tambara–Yamagami fusion rules see [Liptrap](https://arxiv.org/abs/1002.3166).
