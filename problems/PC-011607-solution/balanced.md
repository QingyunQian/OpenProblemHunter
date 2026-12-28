# Equal blocks and a lower bound on quantum advice for witness search

**Strengthening.** Within the distributional graph promise there is a single oracle and a legal coherent decision table for which polynomial-size **nonuniform** quantum search circuits fail even with $`n-\omega(\log n)`$ qubits of quantum advice. The advice may depend on the hidden instance, including the shared component, and is supplied before the random graph draw. The search circuit itself can query the sampled graph. Verification here is on an independent draw at that same hidden instance. The advice requirement is sharp in its leading term, since $`n`$ qubits suffice by supplying the witness itself.

This is a second graph law. It uses the exchange and moment arguments from Sections 3–4 of the [first proof](proof.md), and gives a fresh-draw separation without conditioning on a random component size. The optional same-draw argument in the first proof pertains to its own graph law.

## 1. A quantitative finite statement

Take $`N=2^n`$ with $`10\mid n`$, $`L=N^{9/10}`$ and choose an integer $`b`$ with

```math
12\log_2 n\le b\le n/10.
```

Set

```math
B=2^b,\quad R=N/B,\quad K=L/B,\quad T=2^{\lfloor b/4\rfloor}.
```

There are $`R`$ blocks of $`B`$ vertices, with $`K`$ blocks on the small side. For large $`n`$ at a fresh length, we can choose one hidden $`L`$-set $`S`$ with the following simultaneous guarantees.

* One fixed table, defined independently of $`S`$, gives legal answers for all decision descriptions of length at most $`T`$ with at most $`T`$ graph queries, at most $`T`$ witness qubits and promise gap at least $`1/T`$. Its XOR action is exact also on superpositions.
* For every search circuit described in at most $`T`$ bits, with at most $`T`$ graph queries and access to that decision table on the specified domain, the mean fresh verification success with any $`m`$-qubit advice, $`0\le m\le n`$, is at most

```math
\frac{2^m}{R-1}+O(2^{-b/2}).                                    \tag{A}
```

Here mean success averages the search and verification draws and any circuit randomness. In particular for $`m\le n-2b`$ the bound is $`O(2^{-b/2})`$.

We use explicit finite circuit descriptions and the resource convention of the first proof. Independent ancillary oracle banks may be fixed in advance. Classical advice can be included in the circuit description. Arbitrary mixed quantum advice is allowed within its qubit bound. A search circuit has an $`n`$-qubit output, replacing a failed output by a fixed state if necessary, which can only help its unconditional success.

## 2. The graphs and their verification

### Fixed graphs for the blocks

On any sufficiently large even number $`M`$ of vertices there is a collection of 98 perfect matchings whose union has at least $`a/3`$ edges from each set of $`a\le M/2`$ vertices to its complement. We count edges by color and allow repeated neighbors across colors.

For a fixed set, a uniform perfect matching with at most $`a/100`$ crossing edges has all but at most $`a/100`$ vertices of the set matched inside it. Guess the exceptional subset in at most $`\exp(0.057a)`$ ways by the binary entropy bound in natural logarithms. Expose unmatched nonexceptional vertices in succession. Each successful exposure has conditional probability at most $`a/M`$, since the fraction of remaining possible mates inside can only decrease along successes. At least $`0.495a`$ successes are needed. If the total cut is below $`a/3`$, at least 49 matchings have at most $`a/100`$ crossing edges. For 98 independent matchings the failure probability is therefore bounded by

```math
2^{98}\sum_{1\le a\le M/2}
 \left[e^{1+49(0.057)}(a/M)^{49(0.495)-1}\right]^a=o(1).
```

Indeed each term tends to zero at fixed $`a`$, and the bracket at $`a/M=1/2`$ is less than one.

Add a Hamiltonian cycle alternating colors one and two to get degree 100, assigning the 98 matchings the remaining colors. This has a constant upper spectral gap for normalized adjacency. To check it, take a nonnegative function $`v`$ supported on at most half the vertices. Integrating level-set cuts gives $`\sum_{ij}|v_i^2-v_j^2|\ge\sum_i v_i^2/3`$ with each edge counted once. Cauchy–Schwarz and $`\sum_{ij}(v_i+v_j)^2\le200\sum_i v_i^2`$ bound the Dirichlet sum $`\sum_{ij}(v_i-v_j)^2`$ below by a constant times $`\sum_i v_i^2`$. For a mean-zero real function use its positive and negative parts about a median. Their Dirichlet sums together are at most the original sum and their squared norms together are at least the original squared norm. This proves the gap. A fixed such graph at size $`N`$ serves as NO.

### A shared component in every sample

For fixed $`S`$ assign labels by uniform bijections to the slots of the first $`K`$ and the remaining $`R-K`$ blocks on their respective sides. Put a copy of the fixed size-$`B`$ graph in each block. Call this unwired law $`D_S`$. In every block independently choose a uniform edge of color one and cut it in the cycle. Join the resulting paths end-to-start using color one, in cyclic block order separately on each side. Use a fixed orientation of each original cycle. All colors remain involutions. The actual law $`\widehat D_S`$ has exactly two components in every draw, with vertex sets $`S`$ and $`S^c`$.

Conditional on the unwired data every address is changed with probability at most $`2/B`$. For a fixed input independent of the new cuts, the forward and backward query estimate of Section 3.1 of the first proof bounds the **mean absolute probability change** of any final test by $`O(q^2/B)`$ for $`q`$ queries. Indeed its deterministic estimate is $`Cq\sum_i(u_i^2+z_i^2)`$, and each squared query weight has conditional expectation at most $`2/B`$ on the reference computation. Ancillas and an independent decision table are allowed. The estimate is uniform over input states and hence also bounds the difference of the optima when the input must be chosen before the draw.

### Fresh verification

Use the verifier of Section 2 of the first proof with $`n^2`$ successive compressions. In that notation its effect is $`\Pi C_G^{2n^2}\Pi`$. The centered vector

```math
\xi_S=\frac{L^{-1/2}\sum_{x\in S}|x\rangle-\sqrt{L/N}\,e}
                 {\sqrt{1-L/N}}
```

passes with certainty on actual YES graphs, and the NO error is $`\exp(-\Omega(n^2))`$.

On an unwired graph $`C_G^{2n^2}`$ is within $`\exp(-\Omega(n^2))`$ in operator norm of the orthogonal projection onto block constants, by the block spectral gap. Averaged over the assignment conditional on $`S`$, this projection is identity on the two side constants. By permutation symmetry it is scalar on each side's zero-sum vectors, with scalars $`(K-1)/(L-1)`$ and $`(R-K-1)/(N-L-1)`$ by trace. Both are at most $`1/B`$. Removing the global constant direction and paying for wiring gives, for every state $`\rho`$ independent of this verification draw given $`S`$,

```math
\Pr[\text{accept }\rho]\le
 \langle\xi_S,\rho\xi_S\rangle+O((1+n^4)/B)+\exp(-\Omega(n^2)).     \tag{1}
```

In particular the error is $`O(2^{-b/2})`$ over our range of parameters.

## 3. Concentration for decision and for the best advice

In this section always sample the unwired law. Let $`f(S)`$ denote either of the following quantities.

1. The optimized expected acceptance of a fixed decision verifier with $`w\le T`$ witness qubits.
2. The optimized mean overlap with $`\xi_S`$ of a fixed search channel with $`w=m`$ advice qubits and an arbitrary table independent of $`S`$. Thus for the channel $`\mathcal E_G`$ from advice to output, the quantity is

```math
f(S)=\max_\sigma\ \mathbb E_{G\sim D_S}
           \langle\xi_S,\mathcal E_G(\sigma)\xi_S\rangle .
```


Other independent randomness can be included in the channel. All inputs to the optimization are states selected before observing $`G`$. Put $`d_{ij}(S)=(f(S)-f(S^{ij}))_+`$ for an exchange of $`i\in S`$ and $`j\notin S`$, and $`\delta(S)=\max_{i,j}d_{ij}(S)`$. We verify the two estimates needed by the moment argument for both versions of $`f`$.

**Mean downhill loss at each $`S`$.** Relabel a reference graph by a uniform exchange. For fixed input and fixed final test the mean absolute change is $`O(q^2/L)`$ by Section 3.1 of the first proof, since each address lies at one of the transposed vertices or a neighbor with probability $`O(1/L)`$. In the search version we must also change the target. A hybrid using the new target in the backward reference vector could depend on the exchange. We keep the backward test fixed and bound the mixed term separately.

Write $`\zeta=\xi_S`$, $`P=\zeta\zeta^*`$ and

```math
d=\xi_{S^{ij}}-\zeta=\frac{|j\rangle-|i\rangle}{\sqrt{L(1-L/N)}}.
```

For the original mean output state $`\rho`$, independent of the exchange,

```math
\mathbb E_{i,j}\left| \langle\zeta+d,\rho(\zeta+d)\rangle
                      -\langle\zeta,\rho\zeta\rangle\right|=O(1/L).
```

Indeed the quadratic term is bounded by $`\|d\|^2`$. For the cross term use $`\mathbb E_i|\langle i|\rho\zeta\rangle|\le\|\rho\zeta\|/\sqrt L`$ and likewise outside. In the full difference take the graph change with test $`P`$, the target change on the old output, and the mixed term. The latter is bounded by $`O(L^{-1/2})`$ times the output trace-norm change. Its mean is $`O(q/L)`$ by the ordinary forward hybrid. Testing at the optimizer for $`S`$ proves for both cases

```math
\mathbb E_{i,j}d_{ij}(S)\le C(q+1)^2/L .                         \tag{2}
```


**Worst loss under conditioning.** For any event of probability $`\alpha>0`$ on a uniform $`L`$-subset,

```math
\mathbb E[\delta\mid\text{event}]
 \le C\left(\sqrt{\frac{w+3n+1+\log_2(1/\alpha)}{K}}
              +\frac{(q+1)^2}{L}+L^{-1/2}\right).                 \tag{3}
```

Here are details of the adaptation of Section 3.2. Choose a uniform partition into the $`R`$ equally sized blocks with all their graph data, and independently select $`K`$ blocks uniformly. Their union is exactly a uniform $`L`$-set. Conditional on this union, after putting selected block names first the law is precisely $`D_S`$. Generate the selection by a uniform public list of $`K`$ disjoint ordered block pairs and one independent private fair bit per pair. This is possible since $`2K\le R`$ at large $`n`$.

To the order-prediction observer supply a maximizing state, the maximizing labels $`a,b'`$ for the loss, and a flag for the case of no downhill loss. In the search version supply also one copy of $`\xi_S`$. On a presented ordered pair $`i,j`$ containing one uniform label from each side, apply $`(a\,i)(b'\,j)`$ to the graph labels before running the circuit. With the flag for zero loss, guess fairly. Otherwise use the decision verifier's acceptance as a vote for the displayed order in the decision version. In the search version use a swap test between the output and the supplied copy, whose success probability is one half plus half the overlap.

In correct order the expectation uses the original graph law. In reversed order it uses the law at $`S^{ab'}`$ with one extra uniform exchange, up to exclusions and coincidences of probability $`O(1/L)`$. The fixed-input, fixed-test graph estimate costs $`O((q+1)^2/L)`$ for the extra exchange. For search, replacing the test vector $`\xi_S`$ by $`\xi_{S^{ab'}}`$ costs at most $`O(1/\sqrt L)`$, with no averaging needed. The expected advantage therefore bounds a quarter of the conditional mean loss from below up to these errors.

Conversely choose a uniform public pair index and a uniform label in each of its blocks in the displayed order. Ignoring the pairing except for supplying this challenge gives precisely the experiment above. Given the selected list of blocks as a set and all block data, the selected and unselected members of that random pair are uniform on the two respective lists with independent choices and fair display order. Equal block sizes give uniform labels exactly. Conditioning on the event on $`S`$ does not affect this correspondence. With all public data and the advice, the sum of the $`K`$ individual bit entropy deficits is at most $`\log_2(1/\alpha)+w+3n+1`$. Indeed conditioning costs at most the log reciprocal probability by the relative entropy chain rule, and the Holevo bound charges at most the qubit count, followed by conditional subadditivity as in Section 3.2. The binary entropy inequality bounds mean prediction advantage by a constant times the square root in (3), proving it. The extra target copy is used only by the observer in this proof.

### Resource accounting

Let $`r`$ be dyadic with $`T+2\le r<2(T+2)`$. By the tail integration in Section 4 of the first proof,

```math
D_r=\|\delta\|_r\le C\left(\sqrt{(w+3n+1+r)/K}+(q+1)^2/L+L^{-1/2}\right)
       =O(N^{-31/80}).
```

Here $`T\le N^{1/40}`$ and $`K\ge N^{4/5}`$. The exchange moment argument there uses only (2), the slice Poincaré inequality and $`D_r`$. For $`v_p=\|f-\mathbb Ef\|_p`$ its two cases give

```math
v_2\le C(q+1)\sqrt{D_r},\qquad
 v_{2p}\le v_p+C p(q+1)\sqrt{D_r}+2pD_r
```

at dyadic steps through $`r`$. Hence

```math
v_r=O(r(q+1)\sqrt{D_r}+rD_r)=O(N^{-23/160}).
```

By Markov the probability of deviation above $`N^{-1/10}`$ is at most $`(C N^{-7/160})^r`$ per description. This suffices to union over all strings of length at most $`T`$ and even an additional factor $`n+1`$ for the advice sizes.

For decision, use the table comparing the mean of each $`f`$ to its promised midpoint, and fixed answers for malformed strings. For every fresh entry the unwired mean differs from the actual wired optimum by at most $`N^{-1/10}+O(T^2/B)=o(1/T)`$ on the good event. Thus every answer is legal, including the old answers retained for descriptions fully determined by earlier banks. For search use exactly this fixed table in the second kind of $`f`$ and its union bound. Both events hold simultaneously for some $`S`$. Optimization includes any dependence of the input advice on $`S`$, and the union permits even the choice of description to depend on it.

## 4. The mean search bound

The equal blocks yield a direct estimate. In the experiment with a uniform partition followed by a uniform selection, condition on all the partition and graph data, before selection. Let $`P_{\rm bl}`$ project onto the span of the $`R`$ block uniforms. Then

```math
\mathbb E[\xi_S\xi_S^*\mid\text{block data}]
               =\frac{P_{\rm bl}-ee^*}{R-1}.                     \tag{4}
```

Indeed the vector is a unit vector in this mean-zero subspace and its conditional law is permutation invariant in the block basis. The average has equal diagonal entries and equal off-diagonal entries there, kills $`e`$ and has trace one.

For the fixed search channel the optimum state may know the selection. Every advice density matrix is bounded by $`I_{2^m}`$, so positivity gives the same output upper bound $`\mathcal E_G(I_{2^m})`$ for all selections. This operator has trace $`2^m`$ and is independent of the selection conditional on the block data. Taking (4) against it yields

```math
\mathbb E_S f(S)\le 2^m/(R-1).
```

This estimate would even tolerate choosing the state after seeing the unwired sample. The concentration and wiring comparisons still use the original order.

Choose a simultaneous good $`S`$ from Section 3, convert the search draw to the wired law at cost $`O(T^2/B)`$ and use (1) for independent verification. Since $`N^{-1/10}\le 2^{-b}`$, this proves (A).

## 5. Infinite lengths and scope

Use the bank construction of Section 6 of the first proof, freezing every reachable nontarget bank before setting the table. Use unary resources so that every accessible decision description of length at most $`T`$ has the stated bounds. Previously frozen decisions with their entire dependencies fixed are retained. At each new target choose a large enough multiple of ten and freeze one instance working for all circuits in the finite statement. The conclusions use a single consistent legal completion of the promise oracle.

For each integer $`a\ge3`$ use infinitely many stages with $`b=\lceil4a\log_2 n\rceil`$, interleaving these schedules. Then $`T`$ is at least $`n^a/2`$. Every polynomial-size circuit family, including polynomial classical advice and its decision-query workspace, fits some such schedule by taking $`a`$ larger than its growth exponent. An advice bound of $`n-\omega(\log n)`$ is at most $`n-2b`$ eventually on that schedule. Therefore the success tends to zero there. On further stages with $`b=n/10`$ we get exponentially small success even at $`\lfloor4n/5\rfloor`$ qubits of advice and description and query bounds $`2^{\lfloor n/40\rfloor}`$. These are claims about one sample per bank and a fresh verification draw. They do not assume a decision oracle about the observed sample.

## Checks and related scope

Running `python3 check_blocks.py` checks (4) by integer arithmetic for $`3\le R\le11`$ and all nontrivial selection counts, and exhaustively tests small cycle joins, both components and the changed-address probabilities. See [the output](blocks.txt). The asymptotic and advice estimates are analytic.

The [submission on PC-13100](https://github.com/OpenRSI-Foundation/physics-commons/issues/2840) concerns an unrestricted Boolean oracle. This construction works within the distributional graph model of [Natarajan and Nirkhe](https://arxiv.org/abs/2210.15380). Its decision argument uses the concentration of the optimized value over component choices.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
