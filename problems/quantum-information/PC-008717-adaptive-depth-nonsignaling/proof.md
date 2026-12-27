# A sharp round hierarchy for finite nonsignaling resources of unbounded width

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial solution to PC-008717.** Fix $n\ge3$. In a synchronized layer the parties may use any finite number of independent boxes, with all inputs chosen locally from information before that layer. They have free shared randomness, arbitrary local memory and unlimited processing. Padding with ignored queries allows history-dependent selections within a fixed supply. The layer assigned to a given copy is common to all its terminals. Neither independent terminal orderings nor unbounded depth are assumed to admit such a fixed-depth representation.

Write $d\ge2$ for a bound on the number of possible outputs of **party one alone**, per box per input. Set
$$
q=\operatorname{lcm}(1,\ldots,d),\qquad Q=q^r.
$$
Let the first two parties have binary settings $x,y$. Target a uniform modular box $b-a=xy\bmod p$ with $p\ge2$, with the other parties dummy. For $r$ layers the optimal worst-input total variation error, optimizing even over the resource subject to this alphabet bound, is
$$
\boxed{\quad 0\quad(p\mid Q),\qquad 1/(4Q)\quad(p\nmid Q).\quad}
$$
In fact **one fixed finite resource** depending only on $d$ suffices for the upper bounds for all $p,r$. The same lower bound when $p\nmid Q$ holds for the $n$-way target uniform on $\sum_i a_i=\prod_i x_i\bmod p$ with all inputs binary. In particular, choosing a prime greater than $d$ forces logarithmically increasing depth in the inverse error, even if layer widths grow arbitrarily fast. This necessity does not exclude universality at unbounded depth.

## A coupling that costs a period per layer

Group parties $2,\ldots,n$ together to form Bob and grant him full internal coordination. The cut has a bipartite nonsignaling box at each query. For the $n$-way target, hold inputs $3,\ldots,n$ equal to one, let Alice negate her outcome, and let Bob sum all his outcomes. This gives the required modular law. Total variation cannot increase under these operations. It suffices to prove the two-party lower bound.

Use a cycle of contexts with vertices in order
$$
A_0,\ B_0,\ A_1,\ B_1,\ A_0,\ldots
$$
where each subscript is the setting at that vertex. An edge asks for its actual joint distribution of two local transcripts, reversing the displayed orientation when Bob is first. We need only the correct edge marginals. Vertices with the same setting on different turns of the cycle need not have the same transcript.

**Lifting lemma.** For a cycle of length $L$ divisible by four, fix an input to a single new box at each vertex. On the cycle of length $Lq$ repeating those inputs, there is a joint assignment of outputs realizing the prescribed box law on each edge.

Make a directed layered graph whose vertices at layer $j$ are the local outputs there. Give the arc from $a$ in layer $j$ to $b$ in layer $j+1\bmod L$ the corresponding joint probability. Its incoming and outgoing masses balance at every vertex by nonsignaling. It has a finite nonnegative decomposition into simple directed cycles of weights $w_C$ by repeatedly removing the least edge weight on a positive cycle. Each such cycle makes $k_C$ turns, since every step advances one layer. It visits a particular Alice layer exactly $k_C$ times at distinct vertices, so $1\le k_C\le d$. Its length therefore divides $Lq$. Also $\sum_C k_C w_C=1$ by the unit total flow across a fixed layer.

Choose $C$ with probability $k_C w_C$, choose uniformly one of its $k_C$ starting points in layer zero and traverse it repeatedly around the longer ring. At every occurrence of a given layer a particular arc on $C$ is taken with conditional probability $1/k_C$. Summing over cycles reproduces its weight, proving the lemma. Real probabilities and zero entries cause no difficulty.

Fix all seeds independent of the resource outputs. Initially there is a length-four assignment of the input settings. Suppose a random cycle realizes the correct edge transcripts after some layers. Repeat the entire assignment $q$ times. Condition on the old cycle. Each fresh copy now has specified inputs periodically repeated at the vertices. Apply the lemma **independently to each fresh copy on this same enlarged ring**. On a fixed edge the conditional law of that layer is the correct product law depending only on its two prior histories. Thus after appending the new outcomes the joint transcript law is correct on each edge. This induction, followed by averaging over seeds, makes a cycle of length $4Q$ with the final output law correct on every edge. Taking the common multiple before sampling the new copies is what removes the width from the bound.

If every edge won, traversing one four-edge turn would increment the Alice label by one modulo $p$. Returning after $Q$ turns is impossible if $p\nmid Q$. At least one failure occurs per sample, so the sum of the four conditional loss probabilities is at least $1/Q$. Each loss is a lower bound on total variation because the ideal box never loses. This proves the claimed worst-case lower bound.

## Attainment by one fixed resource

For each prime dividing $q$, take the maximal prime power $h$ of that prime at most $d$. These numbers are pairwise coprime with product $q$. A single resource takes the local inputs (choice of $h$, bit) at Alice and Bob. With matching choices, use the uniform modular relation $b-a=xy\bmod h$. For different choices take independent uniform residues of the respective moduli. The marginals depend only on local inputs. All output labels fit in $0,\ldots,d-1$ and the remaining parties have constant outputs.

In a layer use one independent copy for each $h$ with the same two input bits, and combine by the Chinese remainder theorem to obtain uniform shares modulo $q$. In the first layer input $x,y$. At subsequent digits Alice inputs the product of $x$ and the indicator that all her lower digits equal $q-1$. Bob always inputs $y$. Thus, with digits in little-endian order, their two integers satisfy
$$
B=(A+xy)\bmod Q,
$$
by the carry rule. Alice's digits are independently uniform since their conditional law is uniform. With zero layers use $A=B=0$.

Reduce both values modulo $p$ and add the same shared uniform residue modulo $p$. Conditional on any difference the pair is uniform on that relation. If $p\mid Q$ this is exact. Otherwise the sole error occurs for $x=y=1$ and $A=Q-1$. To spread it equally, choose shared independent uniform bits $s,t$, perform the construction for inputs $x'=x\oplus s$, $y'=y\oplus t$, then correct locally. In integers, with $a_s=1-2s,\ b_t=1-2t$,
$$
a_s b_t x'y'= xy+b_t t x+a_s s y+a_s b_t st.
$$
Multiply both outputs by $a_s b_t$, add $b_t t x$ to Alice's and subtract $a_s s y+a_s b_t st$ from Bob's. This restores the correct relation except on wrap, where the offset is nonzero modulo $p$. Each setting pair now incurs a wrap with probability $1/(4Q)$. Uniform translation ensures the same total variation distance. This attains the lower bound.

## Relation to earlier work

[Dupuis et al.](https://arxiv.org/abs/quant-ph/0701142) give the exact finite-resource obstruction. [Forster and Wolf](https://arxiv.org/abs/0808.0651) study approximate bipartite universality. The [finite versus finite-expected simulation project](https://conjectures.nist.al/results/nonlocality-finiteness-dichotomy/) discusses modular conversion, costs and common-order results. The invariant proved here bounds **approximation at fixed synchronized depth**, independently of the number and probabilities of boxes used in parallel. The grouping argument also differs in scope from [arity-restricted network results](https://arxiv.org/abs/2606.08488). A finite resource with full arity and an increasing number of layers is still allowed by the original question.
