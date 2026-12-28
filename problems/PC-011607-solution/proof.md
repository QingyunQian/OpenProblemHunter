# A distributional graph oracle separating QMA witness search from decision

**Answer.** Yes, in the single-graph distributional model in the question. There is a choice of YES distributions with an actual common connected component for which even coherent access to QMA decision does not suffice. The distribution over graphs is the instance. A decision query tests an optimum with the witness chosen **before** the verifier's graph draw. The output of search must be a witness for that distribution. We allow the search circuit to use a sampled graph itself, held fixed throughout that computation.

More precisely, we use a universal decision oracle on verifier descriptions with thresholds and inverse polynomial gap (the inverse gap can be bounded by a unary parameter). Off the promise any answer is permitted, consistently on repeated queries. Queries can be in superposition. The construction is existential within the expander-distinguishing promise, with a specified graph law below. It does not assert hardness for every distribution or for an oracle that answers decision about the particular graph drawn by the search circuit.

A [second construction](balanced.md) gives the fresh-verification conclusion simultaneously for nonuniform circuits even with quantum advice. It uses the exchange estimates below on exact equal-size blocks.

## 1. Graphs

Take arbitrarily large $`n`$ divisible by 10 and set

```math
N=2^n,\quad R=N^{1/5},\quad K=N^{1/10},\quad B=N/R,\quad
L=KB=N^{9/10},\quad \gamma=N^{-1/10}.
```

Use $`d=100`$ matching colors with loops allowed as in Natarajan–Nirkhe. The graph oracle XORs the neighbor into an answer register, preserving the vertex and color. We first use an auxiliary law $`D_S`$ for each $`L`$-subset $`S`$ of the labels.

* Assign each label of $`S`$ independently to a uniform one of $`K`$ blocks, and each other label to a uniform one of the remaining $`R-K`$ blocks.
* Each block has $`H=(1+\gamma)B`$ slots. Inject its assigned labels uniformly into different slots. Independently for each block and color put a uniform perfect matching on all slots. At an occupied slot whose mate is empty return a self-loop. If there is overflow use the all-loops oracle.

Write $`b_i`$ for the occupancies. With probability $`1-\exp(-N^{\Omega(1)})`$ all $`|b_i-B|\le\gamma B/4`$ by the binomial tail bound. The law is equivariant under arbitrary relabeling, including on overflow.

Here is the actual YES law $`\widehat D_S`$. Condition on the indicated occupancy bounds, connectivity within every block and at least $`\gamma B/4`$ loops of color one in each. In each block select two different such loop vertices uniformly in order. Join the $`K`$ blocks in a cycle and separately the remaining blocks in a cycle. In each cycle replace the outgoing loop of each block and the incoming loop of the next by a color-one edge between them. This preserves the matching convention. Every draw now has precisely the two connected components $`S,S^c`$.

We record the small cost of this modification. Conditional on good sizes, the number $`h=H-b_i`$ of holes in a block is between $`3\gamma B/4`$ and $`5\gamma B/4`$. Having fewer than $`\gamma B/4`$ loops would require at least $`h/4`$ disjoint hole-hole matching pairs. For $`j=\lceil h/4\rceil`$ the union bound is at most

```math
\frac{h^{2j}}{2^j j!}(H-2j)^{-j}\le (C h/H)^j.
```

For a cut of size $`a\le b_i/2`$, expose mates of vertices on the small side. Avoiding the other occupied side has probability at most $`((a+h)/(H-1))^{a/2}`$ per color. There are at least $`a/2`$ exposures and the allowed fraction can only decrease after a successful exposure. Summing the resulting

```math
\binom{b_i}{a}\left(\frac{a+h}{H-1}\right)^{50a}
```

over $`a`$ and the blocks gives $`N^{-\Omega(1)}`$. Indeed up to $`\gamma B`$ the bound is at most $`(2eB(4\gamma)^{50})^a`$, from there to $`B/10`$ at most $`((2eB/a)(4a/B)^{50})^a`$, and above that at most $`(20e(0.6)^{50})^a`$ for large $`N`$. Thus conditioning costs $`N^{-\Omega(1)}`$. Given an original good graph and partition each query position is changed by the wiring with probability at most $`8/(\gamma B)`$. Telescoping the oracle calls from the original computation and using Cauchy–Schwarz costs $`O(q/\sqrt{\gamma B})`$ in mean output trace distance for $`q`$ queries. This argument uses only that the change in a query unitary on a state has norm at most twice the square root of the mass on the altered positions. Consequently for polynomial query bounds the two laws change any fixed test by at most $`2^{-\Omega(n)}`$, uniformly in $`S`$ and in its input state independent of the draw. The same holds for optimized expected acceptance by taking suprema.

## 2. A verifier with a forced witness direction

Take NO distributions supported on constant-gap expanders, for example on a fixed colored expander at each length. Existence in this model also follows from the one-block case of Natarajan–Nirkhe, Lemma 10. Write $`A_G`$ for normalized adjacency, $`e`$ for the uniform unit vector, $`\Pi=I-ee^*`$ and

```math
C_G=I-\frac{100}{256}(I-A_G).
```

Reject the uniform direction and apply $`n`$ successive successful compressions by $`C_G`$, rejecting on any failure. A compression prepares a uniform coin on 256 symbols, applies the neighbor permutation for 100 symbols and identity otherwise, and unprepares and tests the coin. Each colored neighbor permutation is an involution and is implemented with a constant number of XOR queries. The acceptance effect is $`\Pi C_G^{2n}\Pi`$. The spectrum of $`C_G`$ is nonnegative. On NO graphs the acceptance is exponentially small by the constant upper spectral gap. On YES graphs the unit vector

```math
\xi_S=\frac{|S\rangle-\sqrt{L/N}\,e}{\sqrt{1-L/N}},
\qquad |S\rangle=L^{-1/2}\sum_{x\in S}|x\rangle
```

passes with certainty.

In fact, for every state $`\rho`$ independent of the verifier's draw,

```math
\mathbb E_{\widehat D_S}\operatorname{Tr}(\rho\,\Pi C_G^{2n}\Pi)
\le \langle\xi_S,\rho\xi_S\rangle+2^{-\Omega(n)}.
\tag{1}
```

It suffices to check the auxiliary law. By separate permutation symmetry its averaged $`C_G^{2n}`$ is the identity on the two constant directions and scalar on each of the two zero-sum subspaces. Its diagonal entries are exponentially small. To see this, run the corresponding lazy walk for $`2n`$ steps from a fixed label and reveal matching edges only as needed. For good sizes, the probability of a newly exposed mate being empty or at an already visited vertex is $`O(n\gamma+n^2/B)`$ over the whole walk. Previously exposed edges allow ordinary backtracking. Until a bad exposure the walk couples to the lazy walk on the 100-regular tree. Away from the root its distance increment has probabilities $`99/256,1/256,156/256`$ for $`+1,-1,0`$, and at the root it stochastically improves. A sum of independent increments with that positive drift is nonpositive with exponentially small probability. This bounds return probability and hence the diagonal. The scalar on each zero-sum subspace is therefore exponentially small by taking the trace on its label set. Projecting off $`e`$ proves (1).

The rest of the proof prevents search from learning the direction $`\xi_S`$ via decision questions.

## 3. Two different sensitivities of a decision value

Fix any verifier with $`w`$ witness qubits and $`q`$ graph queries. It may use arbitrary other operations independent of $`S`$, including other independent random oracle lengths. Let

```math
f(S)=\max_{\psi}\mathbb E_{G\sim D_S}\Pr[V^G(\psi)\text{ accepts}].
```

Take a maximizing pure witness $`\psi_S`$. For $`a\in S,b\notin S`$ write $`S^{ab}=S-\{a\}+\{b\}`$ and put

```math
d_{ab}(S)=(f(S)-f(S^{ab}))_+,\qquad
\delta(S)=\max_{a,b}d_{ab}(S).
```


### 3.1 Mean loss under an exchange

For every $`S`$, with a uniform exchange,

```math
\mathbb E_{a,b}d_{ab}(S)\le C q^2/L .
\tag{2}
```

We prove a bound on the average **absolute probability change** for any fixed input witness, which implies (2) by using $`\psi_S`$ and testing the same state at $`S^{ab}`$. Couple by transposing the labels $`a,b`$ on the sampled graph. Condition on the reference graph and purify the reference computation. The changed positions $`D`$ are contained in the vertices $`a,b`$ and their neighbors. Every fixed query position belongs to $`D`$ with probability $`O(1/L)`$.

Here the ordinary square-root hybrid bound alone would be insufficient. Let $`\phi_i`$ be the reference state just before call $`i`$, $`\Phi`$ the final state, and $`v_i`$ the vector obtained by running the reference suffix after call $`i`$ backwards on $`P\Phi`$, with $`P`$ the final acceptance projector. Put $`u_i=\|1_D\phi_i\|`$ and $`z_i=\|1_Dv_i\|`$. The state change $`\Delta`$ at the end has norm at most $`2\sum_i u_i`$. Also

```math
|\langle P\Phi,\Delta\rangle|\le
\sum_i 2u_i\left(z_i+2\sum_{j>i} z_j\right).
```

Indeed in the forward telescoping sum the difference at call $`i`$ has support in $`D`$, norm at most $`2u_i`$, and is propagated by the changed suffix. Running that suffix backwards on $`P\Phi`$ differs from the reference backward vector by at most $`2\sum_{j>i}z_j`$, by backward telescoping. XOR queries preserve the address register. Bounding the probability change by $`2|\langle P\Phi,\Delta\rangle|+\|\Delta\|^2`$ now gives at most $`C q\sum_i(u_i^2+z_i^2)`$. Averaging proves (2).

### 3.2 Worst loss, including rare conditioning events

Let $`S`$ now be uniform on the $`L`$-slice. For **every** event $`\mathcal A`$ on $`S`$ of probability $`\alpha>0`$,

```math
\mathbb E[\delta(S)\mid\mathcal A]\le C\left(
\sqrt{\frac{w+2n+\log_2(N+1)+\log_2(1/\alpha)}{K}}
+\gamma+\frac{(q+1)^2}{L}+\exp(-N^{c})\right)
\tag{3}
```

for some absolute $`c>0`$. We give the information argument in detail.

Give an observer $`G\sim D_S`$, the witness $`\psi_S`$ and two labels $`a,b`$ maximizing the loss. The advice costs $`w+2n`$ qubits, using classical basis states for the labels. First consider the following challenge. Choose independent uniform $`x\in S,y\notin S`$ and present them in random order $`(i,j)`$. The observer runs the verifier on the given witness with graph relabeled by $`(a\,i)(b\,j)`$, using an arbitrary convention for coincidences.

In the correct order the expected acceptance at fixed $`S`$ is $`f(S)`$ up to $`O(1/L)`$ by symmetry. In reverse order the new subset is $`S^{ab}`$ with a further exchange removing $`x`$ and adding $`y`$. Conditional on distinctness these are uniform apart from the two excluded labels. By the absolute-change proof of (2) for the **same input** $`\psi_S`$ at $`S^{ab}`$, the resulting average acceptance is at most $`f(S^{ab})+O((q+1)^2/L)`$. The challenge is independent of $`G`$ given $`S`$. For a set where all exchanges increase $`f`$, the positive part in $`\delta`$ needs care. In that case include a one-bit flag in the advice and output an independent fair coin. This extra bit is absorbed in the constant in (3). Thus the advantage over guessing the order at random is at least half the conditional average worst loss up to $`O((q+1)^2/L)`$.

To upper bound the advantage we give even the block partition and slot data. Consider first the following **unconditioned** experiment. Generate the $`R`$ blocks by independent uniform assignment of all labels to blocks, with the same matching and overflow convention. Independently choose a uniform $`K`$-subset of blocks and let $`S`$ be its union. Then $`|S|`$ is binomial with mean $`L`$ and its probability of equaling $`L`$ is at least $`1/(N+1)`$ since $`L`$ is a mode. Conditional on that event and on $`\mathcal A`$, this gives precisely the required law on $`S,G`$, up to a harmless random naming of blocks. At fixed $`S`$ the selected block names can be permuted to the first $`K`$, and the assignments on each side are independent and uniform.

Realize the uniform block subset by forming $`K`$ disjoint ordered pairs of blocks uniformly, then choosing one block from each pair by independent fair bits $`X_1,\ldots,X_K`$. All remaining blocks are unselected. Let $`Z`$ contain the public pairing, all block, slot and graph data, but not the bits. Before conditioning, $`X`$ is uniform independently of $`Z`$. After conditioning on the event above, its conditional Shannon entropy satisfies

```math
H(X|Z)\ge K-\log_2((N+1)/\alpha).
```

Indeed the relative entropy of the conditioned joint law from the original joint law is at most the logarithm of the reciprocal conditioning probability. Apply the chain rule with $`Z`$ first. If $`U`$ is the advice register, the Holevo bound and conditional entropy subadditivity give

```math
\sum_{i=1}^K(1-H(X_i|ZU))
\le K-H(X|ZU)\le\log_2((N+1)/\alpha)+w+2n+1 .
```

The conditional entropies with quantum side information are von Neumann entropies in bits. By data processing and the binary entropy bound $`1-h_2(1/2+b)\ge 2b^2/\ln 2`$, prediction of a uniform-index bit has advantage at most the square root term in (3) times an absolute constant. This applies even when the measurement depends on the index and all public data.

To relate the experiments, choose a uniform pair index and take one uniform label in each of its two blocks, in the public order. Predicting which came from the selected side predicts that bit. Conditional on the selected blocks and on the graph data before revealing the pairing, the two blocks, viewed selected first, are independent uniform choices from the selected and unselected lists, and the displayed order is fair. This remains true after conditioning since the event depends only on the union. When block sizes are good, this sampling of labels is within $`O(\gamma)`$ in total variation of independent uniform labels on the two sides. Bad occupancies have exponentially small probability even after conditioning on $`\mathcal A`$, since the size tail bound holds at every fixed $`S`$ of size $`L`$. Empty blocks can be handled by a random guess. Use the observer just described, ignoring the extra public data except to supply the challenge labels. This proves (3).

## 4. Simultaneous concentration and legal coherent answers

Write $`\|\cdot\|_r`$ for the $`L^r`$ norm on the uniform slice. First, (3) implies

```math
D_r:=\|\delta\|_r
\le C'\left(\sqrt{(w+O(n)+r)/K}+\gamma+(q+1)^2/L+\exp(-N^c)\right)
\tag{4}
```

for $`r\ge 2`$. In fact for $`t\ge0`$ the upper bound in (3) with $`\alpha=e^{-t}`$ is exceeded with probability at most $`e^{-t}`$, by applying (3) to that upper tail if it has larger probability. Thus one can dominate in distribution by the same expression with $`t`$ an exponential random variable of mean one. Its square root has $`r`$-norm $`O(\sqrt r)`$.

For completeness, if $`S'`$ results from one uniform exchange, every real function $`F`$ satisfies

```math
\operatorname{Var}(F)\le \frac L2\,\mathbb E (F(S)-F(S'))^2 .
\tag{5}
```

Expose $`L`$ distinct labels in uniform order and use the Doob martingale for $`F`$ of the resulting set. Each conditional increment variance is half the mean squared difference of conditional expectations for two independent next choices. Couple completions by transposing the two choices and use Jensen. The second choice can be drawn independently of the first completion given the prefix. If it lies in the completed set, the resulting sets coincide. Otherwise it is uniform outside, and the label it replaces is uniform in the completed set after averaging over the order. The probability of landing outside depends only on the step. Summing gives (5).

Let $`m=\mathbb E f`$ and $`v_r=\|f-m\|_r`$. Applying (5) to $`f`$, using symmetry to orient exchanges downhill in $`f`$, then bounding $`d_{ab}^2`$ by $`\delta d_{ab}`$ and applying (2) gives $`v_2^2\le Cq^2\mathbb E\delta`$. Next apply (5) to $`F=|f-m|^p`$ for dyadic $`p\ge2`$. On an exchange with $`f(S)> f(S')`$,

```math
|F(S)-F(S')|\le p\,d_{ab}(S)(|f(S)-m|+\delta(S))^{p-1}.
```

Use symmetry, (2) and Hölder (with an extra constant factor function $`1`$ inside the expectation) to obtain

```math
\begin{aligned}
v_{2p}^{2p}
&\le v_p^{2p}+Cp^2 q^2\,\mathbb E\left[\delta(|f-m|+\delta)^{2p-2}\right]\\
&\le v_p^{2p}+Cp^2q^2 D_{2p}(v_{2p}+D_{2p})^{2p-2}.
\end{aligned}
```

If $`v_{2p}>0`$ and $`v_{2p}\ge 2p D_{2p}`$, divide by $`v_{2p}^{2p-2}`$ and use $`v_p\le v_{2p}`$ and $`(1+1/(2p))^{2p}\le e`$. This gives $`v_{2p}\le v_p+C p q\sqrt{D_{2p}}`$. In the other case $`v_{2p}\le 2pD_{2p}`$. Consequently for any polynomial bounds on $`q,w,r`$, with $`r\ge2`$ dyadic,

```math
v_r\le 2^{-\Omega(n)}
```

uniformly in the verifier. Indeed $`D_r`$ is exponentially small by (4), and the multipliers sum to at most a polynomial.

Now bound description lengths by any polynomial $`s(n)`$ and resources and inverse gaps by arbitrary fixed polynomials. With probability $`1-2^{-\Omega(n)}`$ over $`S`$, **all** these descriptions at once have optimized acceptance for $`\widehat D_S`$ within one quarter of their threshold gap of their respective means $`m`$ for $`D_S`$. For example apply Markov at one eighth of the minimum gap, using a dyadic $`r`$ between $`s(n)+2`$ and $`2(s(n)+2)`$ and summing over fewer than $`2^{s(n)+1}`$ strings. Use Section 1 for the remaining error.

For each string give the answer obtained by comparing $`m`$ to the midpoint of the thresholds. Give arbitrary fixed answers to malformed strings. This is a single truth table **independent of** $`S`$ and the graph, and is legal on the entire indicated domain for every $`S`$ in the good event. In particular there is no dependence issue from queries being chosen after examining the graph. On that event even the XOR unitary for the answers agrees exactly with this fixed table on all accessible strings.

## 5. A single sample with the fixed answers cannot supply the witness

Take any polynomial-query search algorithm using this fixed table. The table may have unbounded implementation cost. It is simply part of the graph-independent inter-query operations. Consider its mean overlap probability with $`\xi_S`$ for a uniform $`L`$-set $`S`$ and a sample from $`\widehat D_S`$. By Section 1 we may first work with $`D_S`$ at exponentially small additive cost.

Start with the unconditioned assignment and matching experiment from Section 3.2, with a uniform independent $`K`$-subset of blocks. Write $`U`$ for its union. Given all graph and block data before this selection, the search output $`\rho`$ is independent of the selection. Thus

```math
\mathbb E\operatorname{Tr}(\rho\,P_U)=K/R,
```

where $`P_U`$ projects onto labels in $`U`$. In particular the expected overlap with the uniform unit vector on $`U`$ is at most $`K/R`$ (use zero for the empty set).

We must still enforce the exact size. Put $`a=||U|-L|`$. Except with probability $`\exp(-N^{\Omega(1)})`$, $`a\le L^{2/3}`$ and the original block sizes are good. Move $`a`$ uniform labels without replacement from the side with surplus to the opposite side, choosing each moved label's new block independently uniformly among the destination blocks. Let $`S`$ be the resulting selected union. It is uniform by symmetry. Retain all unmoved assignments, restrict the old injections to the retained labels, and insert the new labels uniformly without replacement into free slots of their new blocks. Keep all the matching permutations.

This produces exactly the desired joint distribution. Indeed conditional on the original sides and the chosen moved labels, the block assignments after moving are independent uniform on the appropriate sides. A uniform injection restricted to the retained labels and extended uniformly remains uniform, and the matchings are independent. To include exceptional sizes, make the moves at the assignment level irrespective of overflow, sampling fresh uniform injections if the original injections did not exist, and using the stipulated overflow oracle whenever required. The bounds on $`a`$ and good sizes are used only to estimate the error.

Given the original block and matching data and selected blocks on the indicated good event, a fixed address changes with probability

```math
O\left(\frac aL+\frac{a}{K\gamma B}\right).
```

The queried label or an occupied mate may move with probability at most $`2a/L`$ in total. For an empty mate to become occupied the destination block must be chosen and the particular slot filled. There are at least $`K`$ possible destination blocks and at least $`3\gamma B/4`$ free slots in each before the insertion. Even $`L^{2/3}=N^{3/5}`$ is $`o(\gamma B)`$, so overflow is impossible here. Hybridizing from the old computation gives exponentially small mean trace distance for polynomially many queries. Also the distance of unit vectors between the uniform state on $`U`$ and $`\xi_S`$ is $`O(\sqrt{a/L}+\sqrt{L/N})`$ by inclusion of the smaller set in the larger. It follows that expected overlap probability with $`\xi_S`$ is exponentially small for the exact law as well.

Apply (1) with the fresh verification draw independent of search conditional on $`S`$. Thus expected verification success is exponentially small. The conclusion persists on restricting to the simultaneous good event of Section 4. There exists a good $`S`$ defeating the reduction, even when search may return a mixed state. A constant probability of preparing witnesses of constant acceptance would already contradict this bound.

### Optional stronger sample convention

There is also a way to rule out constant acceptance when the output is checked on the very graph used by search. Append the verification to the search circuit before both hybrids above. They still cost exponentially little. On the initial unconditioned graph the whole circuit with the fixed answers is a quantum query test on the matching-block distribution $`P_{M,R}`$ of Natarajan–Nirkhe, with $`M=(1+\gamma)N`$. The selection of blocks is invisible and unused in this test. On $`P_{M,1}`$, keeping precisely the same fixed table, the final verification has $`o(1)`$ acceptance even on graph-dependent states, by the constant gap with high probability (their Lemma 10). A constant advantage would contradict their Theorem 25, the Ambainis–Childs–Liu lower bound $`\Omega(N^{1/4}/\log N)`$ for $`1<R<N^{1/4}`$. The exceptional overflow convention costs $`o(1)`$, and extra independent randomness can be averaged or fixed. Legality of the table on $`P_{M,1}`$ is unnecessary for a query lower bound. This extra observation is separate from the independent-draw proof.

## 6. One oracle

Use a product of independent graph banks indexed by length, with one draw per bank during a computation. The universal decision problem takes polynomially clocked verifier descriptions (including input and unary resource bounds) and uses optimum expected acceptance over its own draw. Other banks in Sections 3–5 can always be included as independent randomness, with their distributions fixed.

Enumerate clocked polynomial-time reductions. At a stage choose a sufficiently large fresh multiple of ten beyond everything fixed earlier. Use the fixed verifier of Section 2 at that length. Bound all graph lengths and decision strings the reduction can address, including all graph lengths reachable within any such decision verifier. These are finite polynomial bounds by the encoding. Fix all still-free intervening and reachable graph banks other than the target to NO expanders. At the target choose a good $`S`$ as in Section 5 and fix the YES law. Set all accessible new decision answers using Section 4. Previously fixed answers have all their dependencies fixed already and are independent of the new bank. Keep them, since any old off-promise choices remain legal. Future stages preserve this finite construction. Small exceptional lengths can be handled by a fixed rejecting verifier branch and fixed NO instances.

Complete unused graph banks and truth-table entries consistently. This gives a single distributional graph oracle and a legal completion of QMA decision for which every reduction fails on a YES input. Equivalently, no reduction required to work with all legal off-promise answers can solve the search problem here. The unary resource convention ensures the argument covers polynomially bounded coherent queries to arbitrary QMA verifier families. $`\square`$

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
