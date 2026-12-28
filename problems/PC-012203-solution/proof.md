# Hiding NP answers while preserving a second-level search obstruction

**Theorem.** There is a Boolean oracle $`O`$ with

```math
\mathsf{NP}^O\subseteq\mathsf{BQP}^O,\qquad
 \Pi_2^{\mathsf P,O}\not\subseteq\mathsf{BQP}^O .
```

The complement of the separating language also gives the $`\Sigma_2`$ separation.

The strategy of recursively encoding answers and the sensitivity problem it raises are from Aaronson–Ingram–Kretschmer [AIK, Conjecture 5 and Section 6.2]. We treat the first level. Two features of the proof will be useful.

* A layer of signs obtained from Gaussian pairs fools even very rare bounded-depth events in a **relative** sense down to a prescribed floor. This includes events testing uncommonly many changes of answers. The number of rows is not a hybrid loss.
* In comparing an input with many alternatives, a row may have to change for more than one alternative, and different alternatives also change the lower data passed to the formula. We select a random subset of alternatives, exposing base rows only outside their union. Surviving witnesses then give tests of independent fresh samples and tests of bounded overlap on the common base sample. This avoids treating the changes as disjoint.

A [second construction](advice.md) uses these estimates to give an average-case separation even with quantum advice. It changes the unary language and strengthens the replacement estimate.

## 1. A label stored in a Boolean array

For a length parameter $`t`$ put $`N=2^{t^2}`$ and let $`H`$ be the normalized Walsh matrix of order $`N`$. To encode a sign $`b\in\{1,-1\}`$ make $`r_t=2^{\lceil\log_2(t^2)\rceil}`$ independent pairs $`(X,Y)`$ of sign arrays of length $`N`$. The whole collection for **one label** is called a row. In one pair take a standard normal vector $`G`$ and put $`G'=b HG`$. Conditional on these, draw independent signs with respective means

```math
f(G_i),\quad f(G'_j),\qquad f(z)=\tfrac12\sin z.
```

For $`Z=N^{-1}X^{\mathsf T}H Y`$ we have $`|Z|\le1`$ and

```math
\mathbb E Z=b\frac{e^{-1}}4\sqrt N\sinh(1/\sqrt N).
```

Indeed for standard normals of correlation $`c`$ the mean of the product of their sines is $`e^{-1}\sinh c`$ by the cosine difference formula. Call a row valid for its label if $`b`$ times the average of its $`Z`$'s is at least $`1/32`$. The probability of invalidity is at most $`\exp(-\Omega(t^2))`$ by Hoeffding, uniformly in $`b`$.

Store each sign as $`(-1)^{\text{bit}}`$. With coherent XOR access a Hadamard test reads a sign of mean $`Z`$: use the two diagonal sign gates with $`H`$ between them, taking the matrix element between uniform states. A controlled sign uses lookup and uncomputation. Choosing a fresh uniform pair for every trial gives mean equal to the stored average. Thus every **fixed** valid row gives a bounded-error polynomial-time reader by a constant number of trials. This is the Forrelation principle [RT] with a different bounded mean function.

## 2. A relative comparison for all the rows at once

Let $`n`$ tend to infinity. Consider independent rows, of any prescribed labels, with $`t\ge n`$ and at most $`\exp(\mathrm{poly}(n))`$ total sign coordinates. Let $`F`$ be a zero-one unbounded-fan-in AND/OR/NOT circuit of fixed depth and size at most $`\exp(\mathrm{poly}(n))`$. Let $`p_1,p_2`$ be the probabilities of $`F=1`$ under any two such label choices, also allowing the product uniform law on all signs. For every fixed $`B>0`$, for sufficiently large $`n`$,

```math
p_1\le 2p_2+\exp(-n^B). \tag{1}
```

The statement is uniform in the actual circuits, labels and hardwired side data within the bounds. One can restrict to any subcollection of the rows.

### Relative Fourier estimate

Write $`S`$ for an upper bound on circuit size and variable count, increasing it to account for unfolding into an alternating layered formula. This still has $`\log S=\mathrm{poly}(n)`$ by fixed depth. Set $`\delta=\exp(-n^{B+1})`$. For every restriction $`D`$ of the circuit, on its remaining uniform sign coordinates,

```math
\sum_{|A|=2}|\widehat D(A)|\le \mathrm{poly}(n)(\mathbb E D+\delta). \tag{2}
```

Here are details of the small-probability factor. Use a product restriction initially leaving each variable with probability $`1/2`$, otherwise setting it uniformly. Except with probability $`S(3/4)^w`$ all bottom gates of width over $`w`$ become constant (remove repeated and contradictory literals first). Now expose independent product restrictions with survival $`c/w`$ for a sufficiently small constant $`c`$. By Håstad's switching lemma [H], each current width-$`w`$ DNF or CNF fails to switch to a decision tree of depth at most $`w`$ with probability at most $`2^{-w}`$. Express these trees in the opposite form and merge into the next layer, ending with a decision tree at the root. There are at most $`S`$ switch targets at each stage: the many new terms are inside the width-bounded formula at an original parent. A single surviving gate of width at most $`w`$ can be read directly. Thus for $`w=\lceil C(\log(S+2)+n^{B+1})\rceil`$ and sufficiently large $`C`$ we obtain a decision tree except with probability at most $`\delta/S^2`$. Overall survival $`\theta`$ is at least $`1/\mathrm{poly}(n)`$.

On a good restriction the level-two sum is at most $`w^2`$ times the **acceptance probability under the remaining uniform bits**, by expanding the accepting paths into subcube indicators, each Fourier coefficient of each path bounded by its probability. On a bad restriction use $`S^2`$. Conditional on both variables surviving, the corresponding restricted Fourier coefficient averages to its original value. Jensen and summation prove (2) with the loss $`\theta^{-2}`$.

Write $`\widetilde F`$ for the multilinear extension in mean coordinates. At every $`z\in[-1/2,1/2]^s`$ with $`s`$ the number of variables,

```math
\sum_{i<j}|\partial_i\partial_j\widetilde F(z)|
 \le \mathrm{poly}(n)(\widetilde F(z)+\delta). \tag{3}
```

Leave each variable live with probability $`1/2`$, otherwise assign it a sign with mean $`2z_i`$. Conditional on a specified pair surviving, its restricted level-two coefficient averages to the mixed derivative at $`z`$, by multilinearity. The restricted uniform acceptance probabilities average to $`\widetilde F(z)`$. Apply (2) and pay a factor four.

### Interpolation

Move **every pair** from independent standard Gaussian vectors to its indicated correlation, using cross covariance $`u b H`$ for $`0\le u\le1`$, keeping marginal covariances identity and different pairs independent. At $`u=0`$ the resulting signs are independent fair signs. Let $`p(u)`$ be the expectation of $`\widetilde F`$ of all the latent means. Differentiating for $`u<1`$ gives a sum over correlated coordinate pairs of terms

```math
bH_{ij}\ \mathbb E\big[
 f'(G_i)f'(G'_j)\,\partial_i\partial_{j'}\widetilde F(f(G),f(G'),\ldots)\big],
```

where the indices in $`\widetilde F`$ refer to the corresponding global positions. This follows by differentiating the Gaussian density in a symmetric off-diagonal covariance entry and integrating twice by parts. The derivatives are bounded for each finite circuit. Using $`|f'|\le1/2`$, the covariance derivative bound $`2^{-n^2/2}`$ and the sum over all variables in (3), we get

```math
|p'(u)|\le 2^{-n^2/2}\mathrm{poly}(n)(p(u)+\delta).
```

Integrate the bound on the logarithm of $`p+\delta`$, using continuity at 1 (represent $`G'`$ by $`u b HG+\sqrt{1-u^2}\,G''`$). Comparison via $`u=0`$ proves (1). In particular a small additive bound per row has not been summed over exponentially many rows.


## 3. A row-replacement estimate for many alternatives

This part is purely probabilistic. Let $`F_0,F_1,\ldots,F_R`$ be arbitrary fixed width-$`w`$ DNFs on a layer of independent base rows $`Z`$, with $`w\ge1`$. They need not be the same formula. For each $`i\ge1`$ prescribe a set $`S_i`$ of rows. Each row belongs to at most $`D`$ sets, $`D\ge1`$. Obtain $`Z_i`$ by replacing rows in $`S_i`$ by fresh independent draws of prescribed alternative laws. The fresh draws for different $`i`$ are independent, even for a shared row. The base and fresh rows may have different distributions. We need only the following comparison on $`S_i`$: for each width-$`w`$ DNF $`G`$ of the size used below,

```math
\Pr_{\rm fresh}[G=1]\le 2\Pr_{\rm base}[G=1]+\xi,\qquad R\xi\le1. \tag{4}
```

This includes the formulas formed by deleting terms and fixing external bits. Row interiors need not be product distributions.

Put

```math
U=\sum_{i=1}^R F_i(Z),\quad V=\sum_{i=1}^R F_i(Z_i),\quad
 p=(4wD)^{-1}.
```

For any integer $`h\ge1`$, set $`T=128Dh`$ and $`K=\lceil4T/p\rceil`$. Then

```math
\Pr[V\ge K,\ U\le D]\le (4/p)\big(e^{-T/8}+e^{-T/(64D)}\big). \tag{5}
```


**Selection.** Independently select indices with probability $`p`$ to form $`I`$. Fix all data including replacements for the moment. For each of $`K`$ successful indices (if available), pick one satisfied term. Call it retained if $`i\in I`$ and the term uses no row of

```math
W_I\setminus S_i,\qquad W_I=\bigcup_{j\in I}S_j.
```

Conditional on selecting $`i`$ at most $`wD`$ other indices can spoil it, so the retention probability is at least $`3p/4`$. As the number retained is at most $`K`$, the chance of at least $`T`$ retained is at least $`p/4`$, using $`T\le pK/4`$. There is no independence assumption on these retention events.

**Exposure.** Fix $`I`$ and expose just the base rows outside $`W_I`$. For each $`i\in I`$ discard from $`F_i`$ every term using a row in $`W_I\setminus S_i`$. Substitute the exposed data to obtain $`G_i`$ on $`S_i`$. Every retained term from the preceding paragraph certifies $`G_i=1`$ on the corresponding fresh rows. Also $`G_i=1`$ on the base $`S_i`$ implies $`F_i(Z)=1`$. The $`G_i`$ are determined **before** any rows in $`W_I`$ or fresh draws are exposed; we use all eligible terms, not a data-dependent sublist.

Let $`\mu`$ be the sum of fresh success probabilities for these $`G_i`$. If $`\mu<T/2`$, the probability of at least $`T`$ fresh successes is at most $`e^{-T/8}`$ by independence and Chernoff. Otherwise by (4) the base success mean $`\nu`$ is at least $`(\mu-1)/2\ge T/8`$. The base events read each independent row at most $`D`$ times. The probability of at most $`D`$ successes is at most $`e^{-\nu/(8D)}`$ since $`D\le\nu/2`$. For completeness, for their sum $`Q`$ the read-$`D`$ bound [GLSS] follows here from

```math
\mathbb E e^{-Q/D}
 \le\prod_i(\mathbb E e^{-G_i})^{1/D}
 \le e^{-(1-e^{-1})\nu/D}.
```

Apply Hölder successively to each independent row with exponent $`D`$ on the at most $`D`$ factors using it, padding with ones. After integrating a row each participating factor becomes its conditional $`L^D`$ norm in that row; successive such norms give the displayed product. Markov's inequality at $`Q\le\nu/2`$ gives the stated bound. Integrating over the exposed rows and $`I`$, and paying $`4/p`$ from selection, proves (5). In particular we never condition the unexposed base rows on failure of a DNF.

## 4. The address system and the finite stages

The direct part of the oracle has one array $`A_n`$ with $`R=2^n`$ rows and $`M=2^n`$ columns at each positive integer $`n`$. Use addresses $`0\,1^n0\,i\,j`$ with $`i,j`$ of length $`n`$, of length $`l_n=3n+2`$. The separating language accepts $`1^n`$ exactly when every row has a 1. Reject other strings. This is in $`\Pi_2^{\mathsf P,O}`$.

The other part stores all bounded nondeterministic answers. For each binary description $`y`$ of length $`t`$ interpret it as a padded pair of a machine and its input. The label is $`+1`$ for an accepting path within $`t`$ nondeterministic steps with this same oracle, $`-1`$ otherwise. Use a usual query tape model with initially blank query tape and at most $`t`$ bits per query, rejecting malformed descriptions. Padding can enlarge $`t`$ arbitrarily. The answer is a DNF in the oracle bits of lengths at most $`t`$, of width at most $`t`$ and size $`2^{\mathrm{poly}(t)}`$ by listing accepting paths and query replies. Use a fixed finite-branching machine model.

For $`t`$ above a fixed cutoff, store this label by one valid row as in Section 1. Addresses consist of $`1\,1^t0`$, then $`y`$, a pair index of length $`\lceil\log_2(t^2)\rceil`$, a side bit and a $`t^2`$-bit coordinate. The length

```math
L(t)=t^2+2t+3+\lceil\log_2(t^2)\rceil
```

is strictly increasing and greater than $`t^2`$. All unassigned formats are zero. The answer underlying each row is determined before reaching its length. According to Section 1 a valid encoding always exists by taking the cutoff sufficiently large. For an oracle with every such row valid, any $`\mathsf{NP}^O`$ decider can be encoded with a polynomial clock and sufficient padding, and its label read in $`\mathsf{BQP}^O`$. This holds for the final infinite oracle, not just a finite restriction.

For a diagonalization stage fix a clocked quantum algorithm and an integer $`a\ge2`$ with time and address lengths bounded by $`w=n^a`$ at the large input length used. Choose $`n`$ beyond all frozen lengths, complete lower lengths up to $`l_n-1`$ in order, using zero direct arrays in gaps and valid rows. Consider the following coupled experiments up to length $`w`$.

* In the base array $`A_n`$ each row independently gets a single 1 in a uniformly chosen column. In alternative $`i`$, delete that 1 in row $`i`$. All other new direct arrays are fixed to zero.
* For the new encoded rows, start at $`l_n`$ and use intervals of address lengths $`[u,u^2)`$ beginning with $`u=l_n`$ and replacing $`u`$ by $`u^2`$ each time, truncating at $`w`$. A row here has $`t<u`$, so every label is determined by earlier layers. For the first interval only the direct change at $`l_n`$ is new, and labels reading only shorter data agree. There are at most a constant number of intervals depending on $`a`$.
* In each layer draw independent base rows for their prescribed labels. At alternative $`i`$ copy the base row exactly if the corresponding label agrees, and draw a fresh independent row for its own label if it differs. Do not condition on validity. For the regime of (1) we may fill all rows with $`t<l_n`$ once in common, validly, before starting this experiment: none can depend on the direct change or any of its consequences. Treat them as fixed side data. All remaining random rows have $`t\ge n`$.

With probability $`1-o(1)`$ all encodings used are valid in all experiments. Indeed for each $`t\ge l_n`$ there are at most $`(R+1)2^t`$ samples even counting alternatives, with conditional failure probability $`e^{-\Omega(t^2)}`$ per actual draw. Sum over $`t`$. This separate check is why conditioning on past layers in the comparison below leaves fresh independent rows.


## 5. Sensitivity induction

The direct random array is layer zero. Set $`h=n^{a+4}`$, use $`\xi=\exp(-n^{a+6})`$ in (4) for random encoded rows, and regard the depth and polynomial exponents below as fixed once $`a`$ is fixed. Starting with $`D_{-1}=1`$, at each layer $`j\ge0`$ set $`D_j`$ equal to the value of $`K`$ in (5) with $`D=D_{j-1}`$, $`w=n^a`$ and this $`h`$. These are all polynomial in $`n`$: there are constantly many layers and a step costs $`O(w h D^2)`$. They exceed $`wD_{j-1}`$.

Let $`x,x_i`$ be the entire base and alternative data up to a given layer $`j`$, including common fixed data. We claim for **any fixed** width-$`w`$ DNF $`F`$ on these bits,

```math
\Pr\big[\#\{i:F(x_i)\ne F(x)\}>D_j\big]\le e_j,\qquad
 e_j\le \exp(-h/2) \tag{6}
```

for large $`n`$. The uniformity over formulas is a bound for each one; simultaneous validity is taken only for specified lists by union bounds. The size requirement in (1) is automatic for such DNFs on these bits after deleting duplicate terms: there are at most $`2^{w+1}`$ possible bit positions and at most $`(1+2^{w+2})^w`$ terms.

At layer zero, if $`F(x)=1`$ a fixed satisfied term can be disrupted by at most $`w`$ row deletions. Otherwise use (5) with $`F_i=F_0=F`$, $`S_i=\{i\}`$, and fresh row the deterministic all-zero row. For (4), if a DNF on that row passes at all zero, one witnessing term survives a random single 1 with probability at least $`1-w/M\ge1/2`$. Here $`U=0`$ whenever $`F(x)=0`$. This gives (6) with $`e_0\le e^{-h}`$ for large $`n`$.

For an encoded layer first exclude earlier bad row events as specified below, and also the event that some current row label changes at more than $`D=D_{j-1}`$ indices $`i`$. The latter probability is at most $`2^{w+1}e_{j-1}`$ by the DNF description of labels. Conditional on the lower experiment outside that event, each row belongs to at most $`D`$ sets $`S_i`$ of changed labels. Substitute the lower base and alternatives respectively in $`F`$ to obtain $`F_0,F_i`$ on this layer as in Section 3. Let $`Z,Z_i`$ be the current base and alternative rows.

We first control the common-completion event

```math
E=\{F_0(Z)=0,\quad \#\{i:F_i(Z)=1\}>D\}.
```

For the fixed lower experiment this is a constant-depth test of $`Z`$: expand the count as an OR over subsets of $`D+1`$ indices of the AND of their DNFs. Even this expansion has size $`\exp(\mathrm{poly}(n))`$ since $`D`$ is polynomial. By (1), conditional probability is at most twice that for completely unbiased independent signs plus $`\xi`$. **Under that comparison law one can fix the common signs independently of the lower experiment**. For each fixed string of signs the remaining formula is a single width-$`w`$ DNF on the lower data, evaluated at the lower base and alternatives. Thus after integration the probability of $`E`$ with the good lower event is at most $`2e_{j-1}+\xi`$. We dropped the lower goodness restriction for this last upper bound. The conditional circuits may depend on the lower outcomes; the original $`F`$ is fixed.

When $`F_0(Z)=0`$ and $`E`$ fails, (5) bounds the probability of too many successes under actual replacements by $`e^{-h}`$ for large $`n`$. More precisely we bound the joint event in (5) under the unconditioned row experiment at each good lower outcome. The comparison (4) for exposed tests is exactly (1) on the subcollection of independent rows in $`S_i`$, with the two fixed sets of labels. Finally, when $`F_0(Z)=1`$ a witnessing term loses at most $`wD`$ alternatives: every bit in it, old or new, changes for at most $`D`$ alternatives. For the old bits this follows from the earlier good row events.

For clarity on this last point one can keep every earlier good row event throughout. Let $`b_j`$ bound the probability that **either** some row through layer $`j`$ changes on more than its allowed number of alternatives **or** the test in (6) fails. Direct rows themselves change at only one index. The preceding argument, including the union over current label formulas and the earlier bad event, gives

```math
b_0=e^{-h},\qquad
 b_j\le(2^{w+1}+3)b_{j-1}+\xi+e^{-h}
```

as upper bounds, taking $`e_j=b_j`$ for the individual claims. A row in layer $`j`$ is allowed $`D_{j-1}`$ changed indices. Using the stronger event from the start justifies the old-bit assertion without conditioning any fixed lower test on goodness. Since $`h/w\to\infty`$ and the number of layers is bounded, all the resulting bounds are at most $`e^{-h/2}`$ for sufficiently large $`n`$.

## 6. Quantum hybrid and the infinite oracle

Consequently there exists a simultaneous choice of valid data in which every individual address through length $`w`$ differs from the base in only $`\mathrm{poly}(n)`$ alternatives. Denote an upper bound by $`D_*`$. The base answers YES on $`1^n`$ and every alternative answers NO. This statement concerns the actual Boolean strings of the oracle, including all signs of encoded rows.

Run the clocked quantum algorithm on the base, purifying measurements and padding the query schedule if needed. Let $`p_{t,i}`$ be its squared query weight at query $`t`$ on addresses differing in alternative $`i`$. Then

```math
\sum_i p_{t,i}\le D_* .
```

On the base pre-query state the two XOR gates differ in norm by at most $`2\sqrt{p_{t,i}}`$. Telescoping, with base prefixes and alternative suffixes, gives mean final vector distance at most $`2w\sqrt{D_*/R}=o(1)`$ by Cauchy–Schwarz. Some alternative therefore has acceptance probability within $`o(1)`$ of the base. The algorithm cannot be correct with error at most $`1/3`$ on all these inputs to the oracle experiment. Choose a defeating member, freeze its bits through length $`w`$, and discard the other candidates.

Enumerate clocked uniform quantum algorithms with polynomial time bounds, repeating them at arbitrarily large stages. The construction can fill arbitrarily long gaps in length order because queries specifying each encoded label are strictly shorter than its storage. Later stages cannot alter a frozen computation. Every valid reader in Section 1 works on the resulting fixed Boolean oracle, so $`\mathsf{NP}^O\subseteq\mathsf{BQP}^O`$. The unary all-rows language remains in $`\Pi_2^{\mathsf P,O}`$ and defeats every $`\mathsf{BQP}^O`$ decider. This proves the theorem.

## References

* [AIK] S. Aaronson, D. Ingram and W. Kretschmer, [The Acrobatics of BQP](https://arxiv.org/abs/2111.10409), Conjecture 5, Lemma 46 and Section 6.2.
* [RT] R. Raz and A. Tal, [Oracle Separation of BQP and PH](https://par.nsf.gov/servlets/purl/10121211), for the Forrelation approach.
* [H] J. Håstad's switching lemma as in Theorem 1 of B. Rossman's [notes](https://www.math.toronto.edu/rossman/logsize.pdf).
* [GLSS] D. Gavinsky, S. Lovett, M. Saks and S. Srinivasan, [A Tail Bound for Read-k Families of Functions](https://arxiv.org/abs/1205.1478). The special estimate needed here is derived in Section 3.
* [PC-6563, Section 4](https://github.com/QingyunQian/OpenProblemHunter/blob/b73217a305f9f58e707178cec83b629df41ac936/problems/PC-006563-solution/proof.md), related earlier Gaussian interpolation for a different separation. The present relative estimate and simultaneous replacement argument are proved here.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
