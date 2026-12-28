# PC-15290 · Exponential ground-state connectivity with unrestricted two-qubit gates is NEXP-complete

## 1. Claim and input theorem

For explicitly listed constant-local terms, a binary length bound, unrestricted two-qubit gates and inverse-exponential promises as in the question, the problem is **NEXP-complete** under polynomial-time many-one reductions. This first construction uses a fixed constant locality. See [the two-local strengthening](two-local.md) for a different reduction with real rational two-qubit terms.

We use the following two-proof verifier theorem from [Pereszlényi, Theorem 1.1 and Section 3](https://arxiv.org/pdf/1205.2761). An NEXP instance can be verified by a uniform polynomial-size quantum circuit with two independent polynomial-qubit pure proofs. In the YES case a product of proofs is accepted with probability one. In the NO case every such product is rejected with probability at least $`2^{-p}`$ for a known polynomial bound $`p`$. Use its perfect-completeness circuit with computable constant-size gates. Measurements may be deferred with work qubits and the decisions computed reversibly. The fixed finite-alphabet gates in the succinct coloring verification can be handled as ideal gates with polynomial-time approximable entries. The rounding to a finite Hamiltonian input is addressed below.

[Gharibian and Rudolph, Sections 4, 7 and Appendices A–B](https://arxiv.org/pdf/2206.05243) give small-displacement gate techniques and the sparse separable variant of connectivity. The issue for this problem is that the Hamiltonian is explicitly local and the path need not respect any proof partition. We use independently checked code blocks. Every low-energy trajectory is close to a product after projecting each step. The verification history has much smaller amplitude than the allowable distance to a product, so its entanglement can be created while the verification terms are off. When these terms are on, their local squares control the propagation error on the smaller scale.

## 2. An error-detecting block with exact logical controls

For $`k\ge1`$ logical qubits take a path with $`k+2`$ vertices alternating between types X and Z. Put two physical qubits, labeled 0 and 1, on each edge. At each vertex use the stabilizer that applies the indicated Pauli to both qubits on all incident edges. The checks commute by double overlap. They are independent since on an edge there is just one check of each type, so a product acting trivially requires both endpoints absent. Thus there are $`2(k+1)-(k+2)=k`$ encoded qubits. Every single physical nonidentity Pauli anticommutes with a check.

Each internal vertex carries one logical qubit.

| Vertex | Logical X | Logical Z |
| --- | --- | --- |
| X | X on both qubits of the left edge | Z on qubit 0 of each incident edge |
| Z | X on qubit 1 of each incident edge | Z on both qubits of the left edge |

The pair on the left edge is equivalent on the code to the pair on the right by the vertex check. These words commute with the checks, anticommute in their own row at the same vertex, and commute between distinct logical qubits. In particular on a shared edge the two links use different labels. For adjacent internal vertices the product of their logical Z's is weight two modulo checks: use the Z pair on the common edge at the Z vertex, which switches the choice of qubit on that edge at the X vertex. Arbitrary rotations about logical X, Z and neighboring ZZ are therefore single two-qubit physical gates preserving the code. In particular arbitrary logical one-qubit gates and nearest-neighbor CNOT and SWAP are available in a constant number of these gates, up to irrelevant global phases.

Initialization of the logical zero and one basis states takes polynomial-size circuits by stabilizer elimination (the checks and signed logical Z's specify a full stabilizer). For example reduce successive independent commuting generators to single Z's by single-qubit Cliffords and CNOTs, eliminate their column from the others, then invert the reduction. Any $`k`$-qubit state can be prepared inside the code in $`O(\operatorname{poly}(k)4^k)`$ gates. One explicit method sets successive conditional magnitudes by one-qubit Y rotations controlled by earlier bits and then sets basis phases. For each controlled rotation expand its control projector in at most $`2^k`$ commuting Z strings. Each resulting Pauli rotation is implemented by basis changes and parity accumulation with CNOTs and swaps, followed by uncomputation. The same works for phases. The circuit describing the instance need only prepare the simple endpoints.

For each checked block let $`P_i`$ be its code projector, and put $`P=\prod_i P_i`$ tensored with identity on all remaining qubits. If $`U`$ is any two-qubit gate, its compression $`PUP`$ on this tensor product of codes and the remaining register acts on at most **one** factor, up to a scalar. A gate across blocks compresses to a scalar by expanding in single-site Paulis. A gate between a block and the unchecked register compresses to an operator on that register alone. The compression is a contraction, with no unitarity assumption.

## 3. Construction

Encode the two proof registers separately, and use two additional separate blocks each encoding one switch bit. Leave work space and a unary clock unchecked as one remaining register. Let the verifier gates be $`U_1,\ldots,U_T`$, padding to $`T\ge3`$. On the physical space use the homomorphic substitution of logical Pauli generators from Section 2 in their Pauli expansions, acting as usual on unencoded work. This is a unital star representation since the full Pauli relations hold on the physical space. Each substituted gate is unitary, commutes with the checks, acts as required on the code and is supported on a constant number of qubits. In particular a logical Y uses the union of the corresponding X and Z supports. We continue to write $`U_j`$ for these substitutions.

Let $`s\ge100`$ be a polynomially bounded integer exceeding the total physical width, number of verifier gates, the rejection exponent $`p`$, and the counts of checks and elementary Hamiltonian terms (increase it for fixed constants). Use

```math
m=2^{20s},\qquad \eta=2^{-1000s^3},\qquad
a=\eta^2 2^{-180s},\qquad b=\eta^2 2^{-120s},
\qquad d=0,\quad e=1/2 .
\tag{1}
```

The two distance thresholds can equally be $`1/8`$ and $`1/2`$. The parameter $`s`$ is fixed before writing the coefficients and all of (1) has polynomial bit length. If necessary pad the output to $`s`$ physical qubits by unused zero-initialized qubits in the unchecked register. The pulse construction only uses the active nonswitch qubits.

Let $`K`$ be the sum of the violation projectors $`(I-C)/2`$ for all checks $`C`$, so $`K\ge I-P`$. Let $`D=(I-\bar Z_1\bar Z_2)/2`$ on the two switch blocks, where bars here denote their logical Z words. This is the disagreement projection on the code. Define the ideal Hamiltonian

```math
H_0=\eta^2 K+D\,L.
\tag{2}
```

All terms of $`L`$ act away from the switches, preserve the proof codes and are positive. They implement the following modified circuit history test.

* Penalize each occurrence of 01 on the clock. The legal times are $`|t\rangle=|1^t0^{T-t}\rangle`$.
* Penalize each initially nonzero work bit at time zero, and the rejecting output at time $`T`$. Use respectively the first clock bit being zero and the last being one.
* On legal clock vectors $`\sum_t|t\rangle w_t`$ the propagation contribution is

```math
\frac12\|w_1-\eta U_1 w_0\|^2+
\frac12\sum_{t=2}^T\|w_t-U_t w_{t-1}\|^2.
\tag{3}
```

For step $`t`$ use the three clock positions $`t-1,t,t+1`$ with virtual fixed boundary bits 1 and 0. The transition is $`100\leftrightarrow110`$ in those positions. On the two patterns use the positive block

```math
\tfrac12
\begin{pmatrix}
r_t^2 I & -r_t U_t^\dagger\\
-r_t U_t & I
\end{pmatrix},
\quad r_1=\eta,\quad r_t=1\ (t>1)
```

and zero elsewhere. This preserves the legal subspace and, by self-adjointness, its complement. It has norm at most one.

Thus (2) is an explicitly listed polynomial sum of bounded constant-local terms. Its switches, check sectors and legal-clock sector can be projected without increasing unnormalized energy. The endpoint circuits initialize proofs, work and clock to zero and the switches to logical $`00`$ or $`11`$, respectively. Both ideal endpoint energies are zero.

One can use rational complex matrix entries throughout the actual instance. Approximate the ideal Hermitian local terms with total operator error at most $`a/4`$, retaining Hermiticity. If norm at most one and positivity term by term are desired, first replace a term with a rational Hermitian approximation of error at most $`\zeta`$, add $`\zeta I`$, and divide by $`1+2\zeta`$, using $`\zeta`$ small enough for this same total bound. Local dimension is constant. These operations take polynomial time. It suffices below to get YES energy below $`a/2`$ for (2) and to rule out a NO path of ideal energy below $`2b`$ throughout.

## 4. Preparing a tiny history by unrestricted two-qubit gates

We give details of the displacement bound used for completeness, since having a long path with small step sizes alone would not control its maximum code leakage. The following elementary specialization of small-pulse constructions uses nested commutators.

On at most $`s`$ qubits let $`J`$ be Hermitian with $`\|J\|\le1`$ and $`0<\alpha\le\sqrt{s}\eta`$. There is a circuit of fewer than $`2^{6s}`$ two-qubit gates approximating $`e^{i\alpha J}`$ to operator error at most $`\eta 2^{-200s}`$, such that every prefix differs from identity in operator norm by at most $`2^{-200s}`$.

Expand $`J`$ in at most $`4^s`$ Pauli strings with real coefficients of modulus at most one. The ordered product of individual rotations has error at most $`2(4^s\alpha)^2`$ by expanding the exponentials and bounding the terms of degree at least two. A scalar phase if needed can be supplied by a two-qubit gate. For an individual rotation $`e^{i\theta Q}`$ of weight $`w>2`$, a Pauli word of weight $`w`$ can be obtained up to sign and factor two in the skew-Hermitian commutator of a weight $`w-1`$ and a weight two word: use distinct Paulis on the one overlapping site whose product gives the desired Pauli there. Recursively use group commutators with the new two-site rotation. More explicitly start with a signed weight-two generator $`iQ_2`$ and at the next stage form

```math
W_{j+1}(t)=W_j(t)e^{itP_j}W_j(t)^{-1}e^{-itP_j}.
```

The first nonconstant coefficient is the commutator of the preceding leading coefficient and $`iP_j`$, as follows by subtracting the two orders of multiplication before multiplying by the inverses. Thus at weight $`w`$ the leading term after the identity is $`\pm 2^{w-2} i Q t^{w-1}`$ and the word length $`L`$ is below $`2^{w+1}`$. Choose the sign and $`t=(|\theta|/2^{w-2})^{1/(w-1)}`$. Omit zero terms. Lower weights use direct rotations.

For clarity, every elementary angle has magnitude at most $`t_*=(\sqrt{s}\eta)^{1/s}\le 2^{-999s^2}`$. The degree $`j`$ coefficient norm of a length $`L`$ product of elementary signed rotations in $`t`$ is at most $`L^j/j!`$. Hence the omitted tail from degree $`w`$ is bounded by $`2 L^w t^w\le 2^{1+s(s+1)}|\theta|t_*`$. Comparing with the intended exponential costs additionally at most $`2\theta^2`$. Summing these errors over $`4^s`$ terms and adding the product error gives the asserted bound by (1). There are at most $`4^s 2^{s+1}`$ elementary rotations, so the sum of all absolute elementary angles is below $`2^{-200s}`$. Telescoping unitaries proves the prefix estimate. Existence suffices for this path, independently of the cost of finding $`J`$.

## 5. YES path

With both switches zero prepare the two perfectly accepting proofs separately in their codes, with clean work and the zero clock. Write $`w`$ for the resulting verifier input and

```math
|h\rangle=|0\rangle w,\qquad
|t_*\rangle=\frac1{\sqrt T}\sum_{j=1}^T |j\rangle U_j\cdots U_1 w .
```

These two vectors are orthonormal. On their span take $`J=-i(|t_*\rangle\langle h|-|h\rangle\langle t_*|)`$, zero on the orthogonal complement, and $`\alpha=\arctan(\sqrt T\eta)`$. The ideal rotation maps $`|h\rangle`$ to the normalized vector proportional to $`|h\rangle+\sqrt T\eta|t_*\rangle`$, annihilated by $`L`$ and the checks.

Use Section 4 on the nonswitch registers. During it the switch term is zero, and the code energy is at most $`\eta^2 s\,2^{-400s}`$ by the prefix bound and $`K|h\rangle=0`$. After it the state is within $`\eta 2^{-200s}`$ of the exact history. Flip the first logical switch by its physical Pauli X word in one gate, and the second in one gate. At disagreement the ideal energy is at most $`(s+\eta^2s)\eta^2 2^{-400s}`$ because the comparison vector is annihilated by (2). Both gates preserve the codes. Undo the nonswitch operations in reverse order with the switches now $`11`$. The same bounds apply, and the final state is exactly the required endpoint, including phase by the choice of the Pauli flips. These energies are below $`a/2`$. The preparation and its inverse together with Section 4 fit in $`m`$ gates. In particular, the conditional-rotation construction of Section 2 uses at most $`s2^s`$ controls expanded into at most $`2^s`$ words each, each implemented with $`O(s^2)`$ nearest-neighbor elementary operations, well inside (1).

## 6. NO paths

Suppose instead that a path of at most $`m`$ arbitrary two-qubit gates has every ideal energy below $`2b`$ and ends within $`1/2`$ of the target. Denote its states by $`\xi_j`$ starting at $`\xi_0`$. At every step

```math
\|(I-P)\xi_j\|\le \sqrt{2b}/\eta<2^{-59s}=:\delta .
```

Define $`y_0=\xi_0`$ and $`y_j=P V_j P y_{j-1}`$ for the actual path gates $`V_j`$. These are unnormalized product vectors on the two proof codes, the two switch codes and the entire remaining register. Moreover

```math
\|\xi_j-y_j\|\le j\delta.
```

Indeed compare $`\xi_j`$ first with $`P\xi_j`$ and then use contraction of $`P V_j`$ on $`\xi_{j-1}-y_{j-1}`$, since $`P y_{j-1}=y_{j-1}`$. Thus $`y_j`$ never vanishes and its normalization $`z_j`$ is within $`2m\delta<2^{-38s}`$ of $`\xi_j`$. At most one product factor of $`z_j`$ changes per step up to phase.

Initially both switch-one probabilities in $`z_0`$ are zero and finally both exceed $`1/2`$, by the endpoint norm estimate. At the first crossing of $`1/2`$ by either probability the other is at most $`1/2`$. Their product law has disagreement probability at least $`1/2`$. At this step abbreviate the states to $`\xi,z`$. The normalized projection of $`\xi`$ onto $`PD`$ is defined since $`\|PD\xi\|\ge 1/\sqrt2-2^{-38s}>1/2`$. Its $`L`$ energy is at most $`8b`$ because (2) preserves the sectors. Its distance from the normalized projection of $`z`$ is at most $`4\cdot 2^{-38s}`$ by the normalization inequality. The latter projection leaves the two proof factors separate and independent of all other registers, even though it can correlate the switches.

Keep the switch factors as spectators. Write the legal part of the normalized projected $`\xi`$ as $`\sum_{t=0}^T |t\rangle w_t`$. Illegal norm is at most $`\sqrt{8b}`$. The input check bounds the norm of the part of $`w_0`$ with dirty work by $`\sqrt{8b}`$, and the rejection norm at $`w_T`$ by the same number. By (3) and telescoping,

```math
\|w_t-\eta U_t\cdots U_1w_0\|\le 4T\sqrt b,\qquad 1\le t\le T.
```

Thus the projection onto time zero and clean work has norm greater than $`1/2`$ (the squared loss is at most $`16b+T(\eta+4T\sqrt b)^2`$). Denote its verifier input vector after normalization by $`u`$, retaining the switch spectator. Its final rejection amplitude is bounded by

```math
2\left((\sqrt{8b}+4T\sqrt b)/\eta+\sqrt{8b}\right).
```

This follows by comparing $`U_T\cdots U_1 w_0`$ with $`w_T/\eta`$, removing the dirty component and normalizing. Projecting the comparison product to the same clean head and normalizing costs at most another factor four in distance. Hence there is a product of the two proofs with clean work and an independent spectator whose rejection amplitude is at most

```math
2\left((\sqrt{8b}+4T\sqrt b)/\eta+\sqrt{8b}\right)+16\cdot 2^{-38s}<2^{-s}.
```

The spectator has no effect. Squaring contradicts the NO rejection lower bound $`2^{-p}`$ with $`p\le s`$.

Notice that the product approximation was used on a projection of constant norm. It was **never divided by the small history amplitude**. Only the error from the local propagation and output tests was divided by $`\eta`$. This separation makes the parameters consistent even for exponentially many arbitrary gates.

## 7. Membership

A nondeterministic exponential-time machine guesses the two positions and a net element for each gate and simulates state vectors of exponential dimension. To make the guessed gates genuine unitaries one can use a fixed decomposition of a four-dimensional unitary into at most six complex two-level rotations and diagonal phases by elimination, and grid all angles. Such gates have polynomial-bit descriptions at inverse-exponential resolution and can be evaluated to polynomially many bits of precision. The operator error of a product of $`m`$ gates is at most $`m`$ times the single-gate error. On normalized states the energy error is at most twice the Hamiltonian norm times the state error. The Hamiltonian norm is bounded by the sum of the local norms. Choose total state error smaller than a fixed small fraction of both the distance gap and the energy gap divided by $`1+\sum_j\|H_j\|`$. Polynomial precision, with extra bits for $`m`$, circuit lengths and the logarithm of the dimension, suffices also for state-vector rounding and summation. Compare at the gap midpoints. This proves membership with the stated norm-sensitive final condition, and completes the classification.

## References

* [Gharibian and Sikora, Ground state connectivity of local Hamiltonians](https://arxiv.org/abs/1409.3182) for the connectivity setting.
* [Gharibian and Rudolph, Quantum space, ground space traversal, and how to embed multi-prover interactive proofs into unentanglement](https://arxiv.org/abs/2206.05243), in particular the small-pulse method, Corollary 7.6 and Appendices A–B.
* [Pereszlényi, Multi-Prover Quantum Merlin-Arthur Proof Systems with Small Gap](https://arxiv.org/abs/1205.2761), Theorem 1.1 for the two independent proofs.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
