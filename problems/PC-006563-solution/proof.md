# A public-coin tree with quantum-readable strategies beyond logarithmic alternation

**Theorem.** The answer to PC-6563 is yes. One Boolean oracle suffices. The language is unary (all nonunary strings are no-instances). The classical verifier uses only public coins, classical messages, and a final bit lookup on the game path. Its soundness holds even for a prover with unlimited computation and full knowledge of the oracle.

We use a long public-coin game, give the quantum algorithm and honest prover separate Forrelation encodings of the root and a strategy, and show that circuits of logarithmic depth cannot exploit those encodings. The essential game lower bound is proved in Sections 2–4. In contrast to the one-occurrence projections of [M], a free bit here is copied to a full row. The proof accounts for earlier terms that can become true when those copies are changed.

## 1. The game and its input distribution

For sufficiently large $`n`$ put

```math
R=2^n,\qquad J=2^{\lceil\sqrt n\rceil},\qquad p=1/(100n).
```

Take a tree of height $`n`$. At every internal vertex a row in $`[R]`$ is named by the prover and a column in $`[J]`$ is then chosen by the verifier uniformly and independently. This pair selects the child. The verifier accepts on leaf bit one. The entire tree has $`2^{O(n^2)}`$ vertices. Only the leaf bits are stored directly.

Independently at each vertex choose one special row $`s`$ uniformly. Its $`J`$ child bits all equal the incoming vertex bit. Fill each other row independently from the same law $`\mu`$, which is a mixture in equal proportions of the zero vector and $`J`$ independent Bernoulli-$`p`$ bits. The random object at a vertex consists of the special index and the actual ordinary row vectors (no mixture labels). These objects, called boards below, are independent of the root value. Evaluate downward from either root bit using the same boards.

With probability $`1-o(1)`$ simultaneously throughout the tree,

* every ordinary row has at most $`2pJ`$ ones,
* each board has at least $`R/4`$ ordinary all-zero rows.

Indeed the respective per-event Chernoff errors are at most $`\exp(-\Omega(pJ))`$ and $`\exp(-\Omega(R))`$, sufficient for the stated tree size. Call the second property the supply of zero rows.

On these good boards, from a one the special strategy wins surely. From a zero, conditionally on every transcript so far still at zero, the next child is a one with probability at most $`2p`$ for any prover. Thus on root zero the win probability is at most $`2np=1/50`$. The root bit is determined by the game, for instance by the disjoint bounds on optimal win probability.

## 2. A switching estimate with repeated copies

Use a batch of $`B`$ consecutive levels, with all top vertex bits free and the lower boundary bits called raw coordinates. The boards project each raw coordinate to a constant or to a top variable. A coordinate represents that variable precisely if the entire downward path from the top of the batch uses special rows. Call these the active leaves of the top block. Upper and lower levels of the full tree are outside the batch.

Fix an integer $`a\ge1`$ and take

```math
W=n^a,\qquad L=\lfloor\sqrt n\rfloor,\qquad B=4a+4,
```

so $`L^B\ge W`$ for sufficiently large $`n`$. For any fixed ordered width-$`W`$ DNF $`F`$ on the raw coordinates we prove

```math
\Pr[\text{the batch has the supply of zero rows and the projected canonical tree reaches }W
 \text{ queries}]\le 2^{-nW/2}. \tag{1}
```

There is no term-count or block-count factor here. Normalize each raw term by eliminating repeated literals and discarding contradictions. Terms remain ordered.

For the canonical tree, at a partial top assignment skip terms that are unsatisfiable after projection and the assignments so far. This includes terms requiring inconsistent copies of an unassigned variable. If none remain return zero. Select the first remaining term. If it needs no more variables return one. Otherwise query all its different unset top variables as a group, even if it is killed early, and repeat. The choice within a group can use order of first occurrence.

If the event of (1) holds, choose deterministically one long path truncated at the group boundary first reaching $`W`$ queries. Its total $`t`$ satisfies $`W\le t\le 2W`$. Each newly queried variable has a **desired bit**, the common value for all its active literals in its selecting term, and a **path bit**, the answer used on the path. For that variable mark all the active leaves appearing in this term as touched. Their number is between one and $`W`$. Each variable is queried only once.

### 2.1. Editing the boards

We will encode the projection by a new collection of boards and a short record, recovering the original projection exactly. In the encoded collection evaluate all top bits initially at zero. Make one edit at the root of each queried block, and further edits as follows. There is no change to any other board.

At an edit swap the special designation to a uniformly chosen ordinary all-zero row of that board. Record no index for the swap. The former special row is now filled by a replacement vector. Its law is described below. Every edited vertex has incoming zero in the encoded evaluation. This holds at the top by convention and at every recursive edit by the rule for the parent.

For a desired zero replace the old special row by the zero vector with no recursive edits. For a desired one, a vertex at height $`l`$ above the raw coordinates receives a nonempty set of at most $`L^l`$ touched active leaves in its subtree. At height one fill the old special row using independent Bernoulli-$`p`$ bits conditioned on ones at the touched columns. There are at most $`L`$. At height $`l>1`$, group the touches by child column in the old special row.

* At a column with more than $`L^{l-1}`$ touches prescribe one. There are at most $`L`$ such columns. Leave the entire child projection unchanged.
* At each other nonempty column prescribe zero and recursively edit that child with its touches.
* Use free Bernoulli-$`p`$ draws in the other columns.

All replacement draws and choices of spare rows are made independently conditional on the original projection and the selected path. In particular the edit forest and prescribed positions are determined before these draws.

Under the encoded zero evaluation every touched leaf has its desired bit. Relative to the original projection evaluated on desired bits for queried blocks and zeros elsewhere, only originally active leaves can change. To see this, the newly special ordinary zero row still sends zeros. On the former special row a changed input to an unedited child propagates only down its own special rows. The same observation applies recursively within an edited child. The prescriptions ensure that all touched leaves retain their intended values. This proves both assertions by induction on height.

### 2.2. Decoding, including premature terms

The decoder knows $`F`$, the encoded projection, and a record of instructions described here. It uses the current fully evaluated raw array, starting with top zeros. A pending edit is one whose edited ancestors have been restored but which has not itself been restored. Initially these are the edited top roots. The decoder need not know which top roots they are.

A restore instruction specifies a literal position in the **currently first satisfied raw term**, a level on that literal's address, one desired bit, and the list of columns at this edit with immediate edited children. The address determines the vertex at that level and the row traversed there. We will always point along the original special row of a pending edit. Move the special designation back to this indicated row, discarding its replacement vector, and return the encoded special row to ordinary all-zero status. At the restored vertex use the desired bit as input. If this is a top root set its top variable accordingly. For a restored descendant release the temporary zero input from its parent. Keep a temporary zero input at the listed children that have edits pending. The decoder can implement these overrides by taking the stored column list in the restored special row. Once restored, every board is exactly the original one.

At each group compare the current raw array with the **ideal** array on the original projection using path bits for completed groups, desired bits for all later groups including the current one, and zeros for unqueried blocks. At the start and throughout the restorations of the group we have the following invariants.

* The arrays agree except possibly on original active leaves below pending edits, along the original special row of each such pending vertex.
* All touched leaves of as yet unqueried blocks have their desired values. Completed blocks have been fully restored before setting their path bits.

These hold initially by Section 2.1. Restoring one pending edit keeps them true. Its newly restored special row transmits the desired value except at children held at zero, whose encoded subtrees are left unchanged. Outside that row all ordinary outputs agree with the original. The only residual discrepancies thereupon are below pending children. The desired zero case has no such children.

Let the actual selected term for this group have raw index $`i`$. It is satisfied on both arrays. Its literals use constants, completed variables or the very touches for the new group. Every earlier raw term is false on the ideal array, since that array extends the partial assignment at selection, including all copy identifications.

If a term before $`i`$ is currently first satisfied, some literal of it differs from the ideal array. By the invariant that address traverses the true special row of a pending edit. Give the restore instruction using this position and level. This handles even an earlier term which was unsatisfiable only because of inconsistent copies. If $`i`$ itself is first but a block newly queried in this group is not fully restored, some pending edit there contains a touched leaf of term $`i`$, by construction. Use that literal and the corresponding level. Either step strictly decreases the total number of unrestored edits, and keeps $`i`$ satisfied.

Eventually $`i`$ is first and all the group's new blocks are restored. Give an advance instruction listing one literal position per such block in term $`i`$ and the path bit to assign to it. The decoder reads off the top block names from the positions. Set those path bits and go to the next group. This maintains both invariants with the updated ideal comparison. After the last group all edits are restored. In particular the record uses no term indices, block names or original special indices. The encoder can choose the first available instruction in any fixed order whenever there is a choice.

### 2.3. Weights

Let $`\pi(P)`$ be the product probability of projection $`P`$ and let $`Q`$ be an edited output with kernel probability $`K(P,Q)`$. Write $`u`$ for the number of edits, so $`u\ge t\ge W`$, and $`e_v`$ for the number of edited children of edit $`v`$. For a given $`P,Q`$ the new row choices and replacement outcomes are determined. At each edit, the two uniform index factors in $`\pi(P)/\pi(Q)`$ cancel. One ordinary zero row disappears and the replacement becomes ordinary. The mass of the former is at most one. The probability of the chosen new index in the editing kernel is at most $`4/R`$. The density of the replacement draw relative to $`\mu`$ is at most

```math
2 p^{-L}(1-p)^{-e_v},
```

because of the mixture and the number of prescribed coordinates. This covers a deterministic zero row as well. Consequently

```math
\frac{\pi(P)K(P,Q)}{\pi(Q)}
 \le (8p^{-L}/R)^u (1-p)^{-u}
 =2^{-nu+o(n)u}. \tag{2}
```

Here $`\sum e_v\le u`$. The encoded projection need not have the supply of zero rows.

For fixed $`u`$ the number of records is at most $`2^{O(u(1+\log W+\log B+\log J))}=2^{o(n)u}`$. Indeed there are $`u`$ restores and at most $`u`$ advances. Delimit lists in unary by their lengths. All child lists together contain at most $`u`$ column indices, each costing $`\lceil\sqrt n\rceil`$ bits, and all advance lists together contain $`t\le u`$ positions with bits. Each restore costs one more position, level and bit. The instructions are decoded in order using the first satisfied term anew after each operation.

For a fixed $`Q`$ and record there is at most one original $`P`$. Sum (2) over records, $`Q`$, and $`u\ge W`$, using $`\sum_Q\pi(Q)=1`$ and that the editing kernel has mass one at every bad input. The resulting geometric tail proves (1). Complementation handles CNFs.

## 3. Logarithmic circuit depth on the game

For every fixed $`A,C`$, consider any unbounded-fan-in AND/OR circuit of depth at most $`C\log n`$ and size at most $`2^{n^A}`$, with input negations. With high probability it agrees on the two game leaf arrays generated by the same boards from zero and one. All estimates are uniform over these circuits.

Unroll and layer it as an alternating formula, duplicating gates, merging consecutive identical types and padding as necessary. The log size is polynomial in $`n`$ even after unrolling, since depth is $`O(\log n)`$. Input count is at most $`2^{O(n^2)}`$. Insert unary bottom gates to make bottom width one. Fix $`a`$ so the formula has size at most $`2^W`$. It may be padded to depth at least two. For each stage switch every bottom two-level subformula by a fresh batch of $`B`$ layers using (1). On success each has a decision tree of depth below $`W`$, so can be expressed in the opposite normal form with width at most $`W`$ and at most $`2^W`$ terms or clauses. Merging adjacent gates reduces depth by one, with exact agreement on the entire remaining cube. The size grows by a factor at most $`2^{O(W)}`$ per stage. At the last depth-two formula retain its decision tree.

Each fresh batch is independent of the earlier projections determining its formulas. The total probability of a failed switch while the supply condition holds is at most

```math
2^{O(W\log n)}\, 2^{-nW/2}=o(1).
```

This union bound conditions only on the past batches. The probability that the supply condition fails somewhere is separately $`o(1)`$. Since $`B`$ is constant for the clock, the batches use only $`O(\log n)`$ levels.

Use one unexposed layer above them. Fill all its incoming bits with zero. Given these completed row arrays, each special index is uniform among that board's all-zero rows, by equality of all corresponding product weights. The reference path of the final decision tree is fixed by these completed arrays. Except on the negligible event that some board has too few zero rows, at most $`4W/R`$ is the conditional union bound for hitting a special row on that path. If it misses all of them, *any* array of incoming bits leaves that path unchanged. This proves the claimed agreement for both root values.

## 4. Quantum-readable advice encoded in the oracle

We give the details of the hiding estimate to make its dependence on depth explicit. This is a Forrelation construction following [RT] with a Gaussian interpolation proof. A bit is represented by polynomially many independent pairs of sign arrays of length $`N=2^{n^4}`$. Let $`H`$ be the normalized Walsh–Hadamard matrix and $`\sigma=1/(20n^2)`$. In one pair $`x,y`$ define

```math
Z=N^{-1}x^{\mathsf T}H y,\qquad |Z|\le1.
```

For zero use independent uniform signs. For one take a standard normal vector $`G`$ and use $`G,HG`$ as latent vectors. Conditional on them all signs are independent, with respective means given coordinatewise by

```math
f(v)=\operatorname{clip}(\sigma v,-1/2,1/2).
```


### Reading a bit

For one the mean of $`Z`$ is at least $`\sigma^2/2`$ for large $`n`$. Replacing the clipped vectors by $`\sigma G,\sigma HG`$ gives mean $`\sigma^2`$. The error is at most

```math
2\sigma\big(\mathbb E|f(g)-\sigma g|^2\big)^{1/2}=o(\sigma^2)
```

by Cauchy–Schwarz and orthogonality, with $`g`$ a standard normal scalar. For zero the mean is zero. A polynomial-size quantum circuit with coherent lookups obtains a sign of mean $`Z`$ by a Hadamard test of the amplitude from the uniform state to itself of the product of the two sign phase gates with $`H`$ between them. Controlled phases are implemented by ordinary Boolean lookups and uncomputation.

Use $`n^{14}`$ independent pairs for each bit and threshold at $`\sigma^2/4`$. Except with probability $`\exp(-\Omega(n^6))`$ over encoding, the mean of the stored $`Z`$ values is on the correct side by at least $`\sigma^2/8`$, by Hoeffding. For each such fixed encoding the independent Hadamard tests have error $`\exp(-\Omega(n^6))`$ by the same estimate. These are separate bounds on the encoding and the reader.

### Hiding a bit from logarithmic depth

Let $`F`$ be a zero-one circuit as in Section 3 with inputs a single pair of arrays and arbitrary fixed side bits. All its restrictions have level-two Fourier absolute sum at most

```math
M_2=\exp(O(\log^2 n)). \tag{3}
```

Here and below constants may depend on the fixed circuit bounds. We include a derivation. Use an alternating layered formula as before, of size $`S=2^{\mathrm{poly}(n)}`$, enlarging $`S`$ to include $`2N`$. Set $`w=\lceil c_0\log_2(S+2)\rceil`$ for a sufficiently large absolute $`c_0`$. Under a uniform product restriction keeping each bit with probability $`1/2`$, each bottom gate of width greater than $`w`$ becomes constant except with probability at most $`(3/4)^w`$, after removing duplicates and tautologies. At each further stage expose an independent product restriction with survival probability $`c_1/w`$, fixing the other live bits fairly. Håstad's switching lemma [H] bounds the probability of decision depth at least $`w`$ for a given width-$`w`$ DNF or CNF by $`(C_0c_1)^w`$. Choose $`c_1`$ small. Switch to the opposite form, merging at the parent, and end with a decision tree. At every stage at most the original number of gates need a switch. The new terms below a merged parent belong to its one width-$`w`$ formula, so are not separate switch targets. This gives a decision tree of depth at most $`w`$ except with probability at most $`(2N)^{-4}`$ after survival $`\theta=\frac12(c_1/w)^{O(\log n)}`$, with the exponent chosen by the layered depth.

A decision tree of depth $`w`$ has level-two absolute sum at most $`w^2`$ by expanding its accepting paths as subcube indicators and summing their uniform probabilities. The trivial bound is $`(2N)^2`$. Conditional on survival of a pair of variables, its restricted Fourier coefficient averages to the original coefficient by unbiased fixing. Jensen's inequality and summation bound the original level-two sum by $`\theta^{-2}(w^2+1)`$, proving (3). The argument is uniform under initial restrictions.

Write $`\widetilde F`$ for the multilinear extension in sign coordinates. For any vector of means in $`[-1/2,1/2]`$ the sum of the absolute mixed second partials over pairs of distinct indices is at most $`4M_2`$ (counting unordered pairs). Indeed leave each variable free with probability $`1/2`$ and otherwise fix it with mean twice its desired mean. Conditional on both surviving, the restricted level-two coefficient averages to the corresponding mixed derivative. Apply (3) and Jensen again.

Interpolate the latent Gaussian pair from independent standard vectors to $`(G,HG)`$ by giving the two vectors cross covariance $`tH`$ for $`0\le t\le1`$ with the marginal covariance identities unchanged. At zero the sign arrays are independent uniform. At $`t<1`$ Gaussian covariance differentiation for the expectation of $`\widetilde F`$ on the clipped means gives

```math
\sum_{i,j} H_{ij}\,\mathbb E\left[
 f'(G_i) f'(G'_j)
 (\partial_i\partial_{N+j}\widetilde F)(f(G),f(G'))\right],
```

where $`G'`$ is the second latent vector. This identity follows by differentiating the Gaussian density (each off-diagonal covariance change gives a mixed spatial derivative) and integrating twice by parts. One may smooth the odd clipping function with an even mollifier, preserving the range and Lipschitz bound, then pass to the limit after integration. The derivative is bounded in absolute value by $`4\sigma^2 M_2/\sqrt N`$. Continuity at the singular endpoint follows using $`G'=tHG+\sqrt{1-t^2}\,G''`$ with independent $`G''`$. Thus the distinguishing advantage for a single pair is at most

```math
2^{-n^4/2}\exp(O(\log^2 n)).
```

The same argument works with gates sharing or repeatedly reading a bit, by using the distinct input variables as the Fourier coordinates. This quantitative estimate suffices for a hybrid over all the hints.

## 5. The oracle, machines and diagonalization

For each sufficiently large $`n`$ use one block of the Boolean oracle. Give every address the prefix $`1^n0`$, followed by a tag distinguishing a direct leaf bit from a sign bit. Name a leaf by its $`n`$ row-column pairs. The hints are the root bit and the $`n`$ bits of the zero-based special index at each internal vertex. Use a separate identifier for the root value, and for an index bit use the vertex depth and path and bit position. Append to a hint identifier the copy number, a side bit and the $`n^4`$-bit sign index. All bounded integers can use the fixed binary widths given by their ranges with zero-based indices. Encode signs as $`(-1)^{\text{bit}}`$. Set malformed addresses to zero. These are polynomial-length addresses with polynomial-time uniform access. There is no direct oracle address for an internal value or a strategy move.

Choose boards independently as in Section 1, a fair root $`b`$, and independent encodings conditional on those boards and $`b`$. There are $`2^{O(n^2)}`$ hint bits. With probability $`1-o(1)`$ the boards are good and **all** hint encodings meet the reader margin by a union bound. Call such a block valid. In particular a valid block exists at every sufficiently large length, also with a specified root bit.

Fix a polynomially clocked classical alternating machine, truncated to $`\lceil c\log_2(n+2)\rceil`$ switches for some fixed integer $`c`$, and fix all oracle bits outside the block. Replacing paths exceeding either limit by rejection is sufficient. Its answer on $`1^n`$ as a function of the block is represented by a circuit of the sizes and depths of Sections 3 and 4. To see this, use alternating quantifiers over complete polynomial-length strings of choice bits, one per phase. Pad unused suffixes, and allow an initial dummy phase if the first choice type depends on queries. For fixed strings run the deterministic simulation answering adaptive oracle queries. Its polynomial-depth decision tree in the bits has a DNF with at most exponentially many terms in the clock. Expanding the phase quantifiers multiplies size by at most $`2^{O(\mathrm{clock}\cdot\log(n+2))}`$ and adds $`O(\log n)`$ to depth. This also permits switches depending on earlier answers. Index and clock operations in this expansion are fixed computations once the answers so far are fixed.

For each fixed $`b`$ and boards, replace all hint pairs by independent uniform pairs, one pair at a time. Condition on all *other* pairs at that step. The circuit has only that pair free and the bound in Section 4 applies, irrespective of the fixed side information. The change in acceptance probability over the entire hybrid is bounded by

```math
2^{O(n^2)} n^{14}\, 2^{-n^4/2}\exp(O(\log^2 n))=o(1).
```

In the uniform experiment use the same uniform hints for the two root values and condition on them. Section 3 gives agreement with probability $`1-o(1)`$ over the common boards. Therefore the probability of correctly predicting the fair bit is at most $`1/2+o(1)`$, also in the original experiment. The experiments were **not** conditioned on validity. Subtracting the probability of invalidity now shows that some valid block defeats the machine, uniformly in the fixed outside bits.

Choose a fixed length cutoff large enough for validity to be possible and the reading error times $`n^2+1`$ to be below $`1/3`$. Below it set all bits to zero and reject. Keep default valid blocks of root zero for all other lengths until replaced or frozen. Enumerate machines with clocks and switch constants, repeating each tuple infinitely often. At a stage choose a sufficiently large new $`n`$ beyond the frozen range, replace its block by a valid defeating one with everything else fixed, and freeze every length parameter up to the larger of $`n`$ and the maximum address length accessible on that clock. Later blocks have longer prefixes and cannot change this computation. The limit is a single oracle. An actual polynomial-time decider with logarithmically many switches relative to this oracle would agree with one truncated tuple on all sufficiently large lengths, a contradiction.

Finally set $`L`$ to consist of precisely the strings $`1^n`$ above the cutoff (including the first active length) with root one. The uniform quantum decider reads the root hint. The honest uniform quantum prover reads the $`n`$ bits of the current row at each of $`n`$ rounds using fresh tests. Conditional on any preceding transcript each such bit has the fixed-encoding error guarantee. The union bound gives completeness at least $`2/3`$. The verifier checks the input format and cutoff, rejects malformed messages, samples the columns with fair bits and consults only the final leaf. Its soundness is at most $`1/50`$ by Section 1 irrespective of access to hints. Both algorithms and the classical verifier take polynomial time. Nonunary strings and the finitely many inactive lengths are rejected unconditionally. This proves all the assertions for a total language.

## References and relation to the question

* [M] A. Mantri, [Classical Verification of Quantum Computation Beyond the Polynomial Hierarchy](https://arxiv.org/abs/2610.37635). The game here uses a different recursive distribution, with sparse ordinary rows and many copies of each live bit.
* [RT] R. Raz and A. Tal, [Oracle Separation of BQP and PH](https://par.nsf.gov/servlets/purl/10121211). Section 4 proves the specific clipping, depth and error estimates needed here.
* [H] J. Håstad's switching lemma, in the form of Theorem 1 in B. Rossman's [notes on the switching lemma](https://www.math.toronto.edu/rossman/logsize.pdf). We use this only in Section 4.
* Related [PC-6564 solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/10818). The single-occurrence path encoding there motivates grouping queries. Here the recursive edit and restoration argument handles repeated occurrences and is proved independently.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
