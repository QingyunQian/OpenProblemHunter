# Classical local evaluation without state preparation under a worst-case language assumption

**Theorem.** There is a specified classically evaluatable family of pure states such that, if it is uniformly quantumly preparable under *any* polynomial-length injective representation, then
\[
 \mathrm{EXP}\subseteq\mathrm{PP}/\mathrm{poly}.
\]
Consequently under the assumption $\mathrm{EXP}\not\subseteq\mathrm{PP}/\mathrm{poly}$ the classically evaluatable alternative of PC-16109 has an affirmative answer. This is a worst-case decision-class assumption, not an assumed lower bound on quantum state preparation. It is strong and unproved. The family even has nonnegative real amplitudes. No efficient global amplitude or sampling procedure is asserted.

There are two different obstacles. A preparation description could encode arbitrary nonuniform information, and inverse-polynomial fidelity error can hide the value at any single address. The proof uses advice explicitly and spreads each truth-table value across many evaluations.

## 1. One explicit logical state per length

Fix a binary language $L$ decidable in time $2^{O(m)}$ on $m$ bits and complete for EXP under polynomial-time many-one reductions. For example encode a deterministic machine, its input and unary padding in a self-delimiting format and test acceptance within $2^m$ simulated steps, rejecting malformed strings. Universal simulation still takes $2^{O(m)}$ time, and polynomial padding suffices for any fixed exponential-time decider. A PP/poly algorithm for $L$ gives the same for all EXP by including the advice for all possible polynomially bounded output lengths.

Take $m\ge2$, $r=\lceil\log_2(m+2)\rceil$, $q=2^r$, and a fixed binary presentation of $\mathbb F_q$, e.g. the first monic irreducible polynomial of degree $r$. Let $P$ be the multilinear extension of $L$ on the Boolean cube, with truth values zero and one in the field. It is computable at any field point in $2^{O(m)}$ time by summing the $2^m$ truth values times the corresponding products of $z_i$ or $1-z_i$. Set $K=(m+1)r$. The $K$-qubit logical state is
\[
 |v_m\rangle=q^{-m/2}\sum_{z\in\mathbb F_q^m}|z\rangle|P(z)\rangle .
\]

## 2. Making all small marginals trivial

Put $n=4K$ and $s=\lfloor n/100\rfloor$. Choose a binary matrix $G=[B\ C]$ with $n$ rows and two blocks of $K$ columns each such that

* $Gu$ has weight greater than $s$ for every nonzero $u$,
* $B^\top w\ne0$ for every nonzero $w$ of weight at most $s$.

Such a matrix can be found in deterministic time $2^{O(n)}$. Search the binary Toeplitz matrices in lexicographic order of their $n+2K-1$ diagonals. For a random such matrix $Gu$ is uniform for nonzero $u$. The linear forms for successive rows have distinct pivots at the diagonal indexed by the first nonzero column of $u$ in each row. The transpose of the first block has the same property. Thus the failure probability is at most
\[
 2^{2K-n+nH_2(1/100)}+2^{-K+nH_2(1/100)}<1
\]
for these lengths, where $H_2$ is binary entropy. Testing each candidate by direct enumeration takes single-exponential time as well.

Encode a logical string $y$ by
\[
 V|y\rangle=2^{-K/2}\sum_{b\in\mathbb F_2^K}|Bb+Cy\rangle .
\]
The first condition gives injectivity and separates any two distinct terms by more than $s$ coordinates. For a set $S$ of at most $s$ coordinates the partial trace onto $S$ therefore removes all cross terms. The second condition gives full row rank to $B_S$, making the remaining classical marginal uniform for each $y$. Thus every encoded state has marginal $I/2^{|S|}$ on these sites. Both the encoder and a decoder returning the logical register can be implemented with polynomially many elementary gates **given** $G$, by completing its columns to an invertible binary matrix and using linear reversible gates with Hadamards for the uniform mask.

Take $|u_m\rangle=V|v_m\rangle$ and represent it by $1^n$ at these lengths only. The lengths strictly increase and can be checked in polynomial time. For a $k$-local observable on a specified support, when $k\le s$ return its normalized trace by summing diagonal entries. Otherwise $n<100k$ or $n=100k$ at the loose bound, and a complete state enumeration and direct contraction with the given observable take $2^{O(n)}=\mathrm{poly}(2^k)$ time. All amplitudes on the support of the full state have the same known normalization. Polynomial-bit precision is respected by allowing $O(n)$ guard bits in the sums or by exact arithmetic for binary rationals. If observables are presented as a polynomial list of local terms, apply the same procedure termwise. The evaluator uses no advice, including for finding $G$. This proves classical evaluatability unconditionally.

## 3. Accurate preparation would yield worst-case PP/poly evaluation

Assume a preparation family as in the question, under any allowed representation. In particular, for every $m$ there is a polynomial-size circuit at infidelity $\epsilon=[10^5(m+1)]^{-2}$, with arbitrary workspace. Supply that circuit and $G$ as classical polynomial advice. Decode, discard all workspace and measure the logical address and value. By trace-distance contraction the resulting distribution differs from uniform $z$ paired with $P(z)$ by total variation at most $\sqrt\epsilon$. Ordinary universal-gate approximation to much smaller error can be included, or one may approximate a polynomial number of constant-size gates nonuniformly. Use the conservative bound $\delta=2/[10^5(m+1)]$ for the variation.

Write $N=q^m$. To ensure nonzero postselection for **every** address, replace this distribution with a mixture using a uniform address and zero answer with probability $1/16$. Call an address good if before this mixing its correct joint mass is at least $3/(4N)$ and its incorrect joint mass is at most $1/(16N)$. The bad fraction is at most $20\delta$ by summing deficits on correct pairs and excess on incorrect pairs. On a good address, conditioning the mixture on that address gives the right answer with probability at least
\[
 \frac{(15/16)(3/4)}{(15/16)(3/4)+(15/16)(1/16)+1/16}> 4/5 .
\]
On all addresses, including bad ones, conditioning succeeds with probability at least $1/(16N)$.

For any fixed Boolean input $x$ and uniform direction $v\in\mathbb F_q^m$, choose the same $m+1$ distinct nonzero $t_j\in\mathbb F_q$ and query the locations $x+t_jv$. Each is uniform marginally. The chance that even one is bad is at most $20(m+1)\delta<1/100$. On a line of all good points, exact values recover $L(x)=P(x)$ by interpolating a univariate polynomial of degree at most $m$ at zero.

**Fix the directions before postselection.** By independent draws and a Chernoff bound, a list of $O(m)$ directions exists for which more than three quarters of the lines are all good for *each* of the $2^m$ Boolean inputs simultaneously. For example $100m$ trials suffice by Hoeffding and a union bound. Include the list in the advice. This step avoids sampling a line with a probability inadvertently reweighted by its postselection rate.

For a given $x$, prepare independent copies for all locations of all lines, with $O(\log m)$ repetitions per location (enough for total error below $1/10$). Postselect that all measured addresses agree with the prescribed ones. This event has probability at least $2^{-\mathrm{poly}(m)}$. Since locations are fixed and the tests are on separate copies, the conditional answer law is a product of the individual conditional laws. A majority with an arbitrary default on ties recovers every good queried value simultaneously with conditional probability at least $9/10$. Interpolate each line separately and take the majority of the resulting Boolean answers, mapping non-Boolean answers to zero. This gives bounded-error PostBQP with polynomial classical advice for $L$.

By [PostBQP = PP](https://arxiv.org/abs/quant-ph/0412187), also with classical polynomial advice, $L\in\mathrm{PP}/\mathrm{poly}$. For the advice step one can use the PP simulation on the pair (input, advice), comparing the two joint postselection probabilities. It need only agree on valid advice and can define an arbitrary language elsewhere. This proves the implication.

## 4. Scope

The costs are polynomial in $n,2^k$ with large exponents and the evaluator can take exponential time at large locality. The argument relies on precisely that access model. It uses no global amplitude-evaluation hypothesis and is compatible with synthesis results given efficient amplitudes. It answers the disjunctive question through classical expectation access. The combined sampling and amplitude version is left open.
