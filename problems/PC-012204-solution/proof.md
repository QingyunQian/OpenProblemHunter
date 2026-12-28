# A single Boolean oracle with both collapses

**Theorem.** There is a Boolean oracle $`O`$ such that

```math
\mathsf P^O=\mathsf{NP}^O,\qquad \mathsf{BQP}^O=\mathsf{EXP}^O.
```


This addresses the question in [AIK, Section 6.1], allowing exponential query lengths. We use direct answers for bounded nondeterminism and hidden answers for bounded deterministic exponential time. The latter may depend on their **own** encoding or on arbitrarily many later encodings within the time bound. In particular we cannot just compute each answer before writing it. Instead we prescribe signs one at a time while maintaining positive mass for all the earlier correctness tests together, under a changing product measure.

The [effective construction](effective.md) also gives deterministic space bounds for deciding the oracle. It uses Sections 1–4 with shorter row indices and replaces the compactness step.

## 1. Two parts of one oracle

Use padded binary descriptions $`y`$ of length $`t`$ of a machine and its input. For definiteness one can encode each of the two strings by a unary length and the bits, then add zero padding. Use the usual oracle tape initially blank, one bit reply per query, and a machine model with at most two nondeterministic choices per step. A $`T`$-step computation can write addresses of length at most $`T`$. Malformed descriptions and timeouts give rejection.

**Direct answers.** At the address $`0\,1^t0\,y\,0^{t^2}`$ put a 1 exactly if the indicated nondeterministic machine has an accepting path in at most $`t`$ steps with oracle $`O`$. For *every* choice of the raw bits described below this defines the direct part uniquely in increasing order of length: the address is longer than $`t^2`$ and all the queries in its definition are of length at most $`t`$. All unused address formats are zero. Padding to a polynomial clock gives $`\mathsf{P}^O=\mathsf{NP}^O`$ regardless of the raw bits.

**Raw bits.** At prefix $`1\,1^t0\,y`$ for each $`t`$ above a fixed cutoff put a row of sign pairs addressed by a $`5t`$-bit copy index, a side bit, and a $`t^3`$-bit coordinate. Store signs as $`(-1)^{\text{bit}}`$. These give

```math
r=2^{5t}\ \text{pairs},\qquad N=2^{t^3}\ \text{signs per side}.
```

Let $`A_y`$ be $`+1`$ for acceptance by the indicated **deterministic** machine within $`2^t`$ steps on $`O`$ and $`-1`$ otherwise. For fixed raw bits this is well-defined since the direct answers already have a definition independent of any correctness condition on rows. We will require the row for $`y`$ to be valid for $`A_y`$ in the following sense.

## 2. Quantum-readable rows

Write $`H`$ for the normalized Walsh matrix of order $`N`$. For one pair of arrays $`X,Y`$ put $`Z=N^{-1}X^{\mathsf T}H Y`$. The row is valid for $`b\in\{1,-1\}`$ if $`b`$ times its mean $`Z`$ over the $`r`$ pairs is at least $`1/32`$. A quantum reader samples a uniform copy using $`5t`$ random bits and performs a Hadamard test with the two diagonal sign operations and $`H`$ between them, from the uniform state to the uniform state. The expected sign is the row average. Controlled phases use ordinary XOR lookups and uncomputation. A constant number of independent trials thus gives error at most $`1/3`$ for every valid row in time polynomial in $`t`$. No loop over all copies is needed.

For each $`b`$ use the following product law across the pairs, following the Forrelation construction of [RT] and the variation in [Q]. In each pair use standard normal $`G`$ and $`G'=bHG`$, and draw independent signs conditional on the latent vectors, with respective means $`f(G_i), f(G'_j)`$ for $`f(z)=\sin(z)/2`$. For correlated standard normals of correlation $`c`$ the expected product of their sines is $`e^{-1}\sinh c`$, by taking the difference of two cosine expectations. Hence

```math
\mathbb E[bZ]=\frac{e^{-1}}4\sqrt N\sinh(1/\sqrt N)\ge\frac1{4e}.
```

Since $`|Z|\le1`$, the probability of row invalidity under this law is at most $`\exp(-\Omega(2^{5t}))`$ by Hoeffding. Call the unconditioned law $`D_b`$, the law conditioned on validity $`D_b^*`$, and the independent unbiased sign law $`U`$.

## 3. Preserving small event probabilities

We need the following estimate for one row. For a Boolean AND/OR/NOT circuit $`F`$ on the row of depth $`O(\log(t+2))`$ with unbounded fan-in and size at most $`\exp(2^{O(t)})`$, put

```math
\delta_t=\exp(-2^{3t}).
```

For all sufficiently large $`t`$, uniformly in $`F`$ with the indicated fixed bounds, in arbitrary hardwired constants and in $`b`$,

```math
\Pr_{D_b^*}(F=1)\ge\tfrac34\Pr_U(F=1)-2\delta_t. \tag{1}
```

The scale in this **relative** bound matters since the conjunction of earlier answers can already have doubly exponentially small probability.

We include the estimates for this parameter regime. Push negations to the leaves and use an alternating layered formula. Its size, including the row dimension $`s=2rN`$, has an upper bound $`S`$ with $`\log S\le 2^{O(t)}`$ even after unfolding and padding layers. Write $`d=O(\log(t+2))`$ for the depth. For every restriction $`D`$ of this Boolean function under the remaining uniform signs we have

```math
\sum_{|A|=2}|\widehat D(A)|\le M(\mathbb E D+\delta_t),
 \qquad M=2^{O(t\log(t+2))}. \tag{2}
```


To verify (2), take $`w=\lceil C(\log(S+2)+2^{3t})\rceil`$. First keep variables with probability $`1/2`$ and fix others fairly. After removing duplicates and contradictions, a bottom gate of width over $`w`$ fails to be forced with probability at most $`(3/4)^w`$. For each successive layer use independent restrictions on the live variables, keeping with probability $`c/w`$ and otherwise fixing fairly. Håstad's switching lemma [H] bounds by $`2^{-w}`$ the probability a given width-$`w`$ DNF or CNF needs a decision tree deeper than $`w`$, for sufficiently small $`c`$. Express each successful tree in the opposite form and merge it with the parent. At each layer there are at most $`S`$ targets since generated terms are inside the formula for an old gate. Stopping with a tree at the root gives failure probability at most $`\delta_t/S^2`$ by taking $`C`$ large. Overall survival is $`\theta=(c/w)^{O(d)}/2`$, so $`\theta^{-2}(w^2+1)\le 2^{O(t\log(t+2))}`$.

The level-two sum of a depth-$`w`$ tree is at most $`w^2`$ times its uniform accepting probability: expand the accepting subcubes and use their measures as bounds on each coefficient. For a bad restriction use $`s^2`$. For each pair the restricted Fourier coefficient conditional on its survival averages to the original coefficient. Jensen and summation with the loss $`\theta^{-2}`$ prove (2).

Let $`\widetilde F`$ be its multilinear extension in sign means. For every $`z\in[-1/2,1/2]^s`$,

```math
\sum_{i<j}|\partial_i\partial_j\widetilde F(z)|
 \le4M(\widetilde F(z)+\delta_t). \tag{3}
```

Indeed leave each variable live with probability $`1/2`$ and otherwise fix with mean $`2z_i`$. Conditional on a pair surviving, the restricted level-two coefficient averages to the desired derivative. Restricted uniform accepting probabilities average to $`\widetilde F(z)`$. Use (2).

Interpolate all pairs simultaneously by taking $`G'=u b HG+\sqrt{1-u^2}\,G''`$ with $`G''`$ independent standard, $`0\le u\le1`$. Write $`p(u)`$ for the expectation of $`\widetilde F`$ of the resulting latent means. At zero the signs are independent fair. Differentiation in the Gaussian covariance for $`u<1`$ gives one term per within-pair cross entry,

```math
bH_{ij}\,\mathbb E\big[f'(G_i)f'(G'_j)
 (\partial_i\partial_{j'}\widetilde F)(f(G),f(G'),\ldots)\big],
```

using global indices for the derivatives. This identity follows by differentiating the density and integrating by parts twice. Our functions have bounded derivatives for each fixed circuit. With $`|f'|\le1/2`$ and (3),

```math
|p'(u)|\le M N^{-1/2}(p(u)+\delta_t).
```

There is no factor counting copies, since (3) sums over the whole row. Now $`M N^{-1/2}=2^{-t^3/2+O(t\log(t+2))}=o(1)`$. Integrate for $`\log(p+\delta_t)`$ and use continuity at 1. This gives $`p(1)\ge 3p(0)/4-\delta_t`$ for large $`t`$. Conditioning on validity changes the probability by at most the invalid mass, less than $`\delta_t`$. This proves (1).

## 4. What a list of EXP computations tests

For arbitrary prescribed signs $`a_y`$ on any list of descriptions of lengths at most $`t`$, consider the event

```math
\mathcal E=\bigcap_y\{A_y=a_y\}.
```

It is a circuit on raw bits of depth $`O(\log(t+2))`$ and log size at most $`2^{O(t)}`$, with absolute constants. In particular these bounds persist after **fixing every raw row except one**.

Indeed unroll each deterministic computation into an OR of transcripts leading to the prescribed answer. A transcript of at most $`2^t`$ query replies contributes an AND of at most $`2^t`$ literals on oracle addresses, each of length at most $`2^t`$. No uniformity of this circuit is needed. Even though query choices are adaptive, each particular transcript fixes every query string along it. There are at most $`2^{2^t+1}`$ possible transcripts per description and fewer than $`2^{t+1}`$ descriptions. Conjoin the tests.

Substitute the direct answers recursively. For a direct bit of length $`m`$ the underlying clock is at most $`\sqrt m`$, and listing nondeterministic choices and replies gives a depth-two formula of size $`\exp(O(\sqrt m+1))`$ on bits of length at most $`\sqrt m`$. Negative literals use the dual formula. Each substitution reduces the maximum relevant length by a square root, stopping at raw bits or constants (small direct lengths bottom out by strict decrease). Starting at $`2^t`$ this costs $`O(\log(t+2))`$ rounds. Even bounding the blowup by $`\exp(O(2^t))`$ at every round preserves the asserted log-size bound. These bounds handle an EXP machine using the full time budget to write long queries. They do not restrict the query tape to polynomial length.

## 5. Choosing the signs without circularity

Set the fixed cutoff sufficiently high for (1) with the constants of Section 4 and the inequalities below. Order all row descriptions by length, breaking ties lexicographically, and call the sequence $`y_1,y_2,\ldots`$. We will specify signs $`b_1,b_2,\ldots`$. After $`j`$ choices use the product measure $`\mu_j`$ on **raw** rows with factors $`D_{b_i}^*`$ for $`i\le j`$ and uniform independent factors for $`i>j`$. Define

```math
E_j=\bigcap_{i\le j}\{A_{y_i}=b_i\}.
```

We maintain

```math
\mu_j(E_j)\ge 4^{-j}. \tag{4}
```

It holds for $`j=0`$. We do **not** condition the product measure on the previous computations.

For $`y_{j+1}`$ of length $`t`$, choose $`b_{j+1}`$ so that

```math
\mu_j(E_j\cap\{A_{y_{j+1}}=b_{j+1}\})\ge\tfrac12\mu_j(E_j).
```

The event on the left is now the fixed event $`E_{j+1}`$. To change the measure to $`\mu_{j+1}`$, fix all rows except this one. The event has the complexity of Section 4, irrespective of whether earlier machines queried this row and irrespective of whether the new computation queried itself. Apply (1) and average over the unchanged other-row marginal. We obtain

```math
\mu_{j+1}(E_{j+1})\ge \tfrac38\,4^{-j}-2\delta_t
 \ge 4^{-(j+1)},
```

since $`j+1<2^{t+1}`$ and $`2\exp(-2^{3t})\le 4^{-j}/8`$ above the cutoff. This proves (4).

For every $`j`$ there is consequently a raw assignment with its first $`j`$ rows valid for their prescribed signs and the first $`j`$ computations producing exactly those signs. These simultaneous requirements are nested closed subsets of the compact product of bit spaces. In fact they are finite-coordinate conditions by Section 4 and finiteness of each row. Compactness gives one assignment meeting every requirement. Add the direct answers determined from it. This is a single Boolean oracle.

## 6. Reading all exponential-time languages

For any deterministic exponential-time oracle decider on input $`x`$ choose padded length $`t=\mathrm{poly}(|x|+1)`$ above the cutoff, large enough that its time bound is at most $`2^t`$. The reader of Section 2 on this description gives its correct answer with bounded error, using coherent queries of length $`O(t^3)`$ and polynomial time. This holds for machines deciding languages relative to the final oracle, since the sign requirements specify those actual computations. Conversely $`\mathsf{BQP}^O\subseteq\mathsf{EXP}^O`$ for every Boolean oracle by classical exponential-time simulation of a polynomial-size uniform circuit, looking up the classical oracle entries when needed. One can use a fixed standard finite algebraic gate set and approximate to a constant below the decision gap. Together with Section 1 this proves both equalities.

## References

* [AIK] S. Aaronson, D. Ingram and W. Kretschmer, [The Acrobatics of BQP](https://arxiv.org/abs/2111.10409), Section 6.1, including the discussion of Heller and of Beigel–Maciel's parity analogue.
* [GLM] E. Goldin, A. Lombardi and T. Morimae, [Quantum Advantage has Few Complexity Implications](https://arxiv.org/abs/2611.05303), Theorem 4.1, for the PSPACE benchmark.
* [RT] R. Raz and A. Tal, [Oracle Separation of BQP and PH](https://par.nsf.gov/servlets/purl/10121211), Forrelation approach.
* [H] J. Håstad's switching lemma as in Theorem 1 of B. Rossman's [notes](https://www.math.toronto.edu/rossman/logsize.pdf).
* [Q] Q. Qian, [Relative comparison at fixed depth](https://github.com/QingyunQian/OpenProblemHunter/blob/134e32f2289be7777b0b46f3a9b76053b8615e67/problems/PC-012203-solution/proof.md), Sections 1–2. The proof here gives the different depth and precision estimates needed for exponential time.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
