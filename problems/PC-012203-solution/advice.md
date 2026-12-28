# A second-level language hard on average even with quantum advice

**Theorem.** There exists a decidable Boolean oracle $`O`$ for which

```math
\mathsf{NP}^O\subseteq\mathsf{BQP}^O,\qquad
 \Pi_2^{\mathsf P,O}\not\subseteq\mathsf{BQP}^O/\mathsf{qpoly}.
```

Here the advice may be an arbitrary quantum state depending on the oracle and the input length. It is shared across the inputs of that length. The complement gives the analogous separation at $`\Sigma_2`$.

This is a stronger version of the [unary separation](proof.md), using **a new oracle**. A unary language itself takes only one bit of advice per length. Instead we use a separate matrix at every string $`x`$. The key is to change many matrices at once to hide the entire truth table from the oracle after the change, while still allowing a comparison for algorithms with advice chosen *before* the change.

## 1. Quantitative statement

For $`|x|=n\ge1`$, let $`A_x`$ have $`2^n`$ rows and $`2^n`$ columns, at addresses $`0\,1^n0\,x\,i\,j`$ with $`|i|=|j|=n`$. Put

```math
L^O(x)=1\quad\Longleftrightarrow\quad \forall i\ \exists j\ A_x(i,j)=1 .
```

Take $`L^O`$ to reject the empty string. The part of the oracle starting with 1 is unchanged in format from Section 4 of the proof. In particular it encodes the answers to bounded nondeterministic computations on this same oracle by separate valid sign arrays. This ensures the first containment.

Write

```math
R=2^n,\quad \ell=\lceil\log_2(n+2)\rceil,\quad
 w=2^{\lfloor n/(128\ell)\rfloor},\quad h=w^2 .
```

At infinitely many lengths $`n`$, simultaneously for all powers of two $`Q\le 2^{n-10}`$, the following holds. Give a quantum circuit a combined budget $`Q`$ for its description in bits and advice in qubits. Allow up to $`w`$ Boolean oracle queries using addresses of length at most $`w`$. Its probability of correctly computing $`L^O(x)`$ on uniform $`x`$ of length $`n`$ is strictly below

```math
\frac12+2\sqrt{\frac{\max(n,Q)}{R}}+2^{-n/3}.                  \tag{A}
```


Use a fixed self-delimiting explicit circuit description with the standard finite algebraic gate set, ancillas and query gates. The description specifies the advice size. A fixed dispatcher can read the classical prefix of a $`Q`$-qubit register and use the specified remaining qubits as advice. Invalid descriptions give a fixed output. Each choice of description and advice fits this model, and we may upper bound by optimizing over the whole register. Branches can be padded to the same query count with an inactive query on the uniform target qubit. No restriction on the precision of the advice is used.

In particular the average success is at most $`1/2+o(1)`$ for every polynomial-size circuit family with polynomial quantum advice on this sequence of lengths. Even the largest displayed budget gives a bound below $`2/3`$ for large $`n`$.

## 2. A block of simultaneous deletions

Fix any finite valid prefix. Take $`n`$ beyond it. Fill gaps as in Section 4 of the proof up to length $`l_n-1`$ for $`l_n=4n+2`$. All new direct arrays other than the ones at $`l_n`$ are zero. We construct a coupled family through length $`w`$.

* Choose $`Y\in\{0,1\}^R`$ uniformly, indexed by $`x`$. In each direct matrix place a single 1 at a uniformly random column in each row, all choices independent. If $`Y_x=0`$, erase the mark in one uniformly random row of that matrix. This gives the base truth table $`Y`$.
* For each $`x`$ with $`Y_x=1`$, independently choose a uniform permutation $`\pi_x`$ of the rows. In alternative $`i\in[R]`$, erase also the mark in row $`\pi_x(i)`$ of **every** matrix with $`Y_x=1`$. Hence the sets of additionally erased rows for distinct alternatives are disjoint.
* Generate the sign rows in successive intervals $`[u,u^2)`$ starting at $`u=l_n`$, stopping at $`w`$ inclusive and starting the next interval at $`u^2`$. Labels in an interval are determined by earlier data since the storage length of parameter $`t`$ exceeds $`t^2`$. Sign rows with $`t<l_n`$ may be filled once validly in common, before sampling the direct matrices, as they depend only on shorter data. In each remaining layer independently draw each base sign row according to its current label. In each alternative copy it if its label agrees, and use an independent draw for the new label otherwise. The draws use the **unconditioned** Gaussian sign law of Section 1 of the proof.

Let $`B`$ be the base, $`B_i`$ the alternatives, $`I`$ an independent uniform choice of index and $`Z=B_I`$. Two facts will be needed.

1. The marginal law of $`Z`$ is independent of $`Y`$. Indeed for any fixed $`i`$, after averaging the permutations, every matrix has one independently uniform empty row and independent uniform marks elsewhere, for every $`Y`$. Conditional on both lower histories, the rows of the next alternative layer have independent laws depending only on its own lower history. This holds whether they were copied or redrawn. Induct on the layers.
2. With probability $`1-o(1)`$ all sign rows of $`B`$ are valid, by summing $`2^t\exp(-\Omega(t^2))`$ over $`t\ge l_n`$. We check this separately at the end. In particular the independence in item 1 is used **before** imposing any validity or overlap requirement.

## 3. Controlling overlap with more layers

We show that with probability $`1-o(1)`$ every address differs from its base value in at most $`D_*<2^{n/16}`$ alternatives. The following adjustments to Sections 2–5 of the proof are needed for the growing query bound.

### Comparison scale

Use $`\xi=\exp(-w^3)`$ in the relative comparison. It holds for fixed-depth tests with log size and log variable count at most $`2^{O(n)}`$. To see this, repeat Section 2 with floor $`\delta=\exp(-2w^3)`$ and switch width $`\lceil C(\log(S+2)+2w^3)\rceil`$ for a sufficiently large constant $`C`$, where $`S`$ bounds the unfolded size and variable count. The bad restriction probability is at most $`\delta/S^2`$. The level-two estimate and derivative estimate now cost $`2^{O(n)}`$ since the depth is bounded by an absolute constant. This is absorbed by the covariance derivative $`2^{-n^2/2}`$. Integrating and comparing via the fair law gives factor at most two and additive error at most $`\xi`$. The number of intervals will grow, but each comparison is for a single layer of fixed circuit depth.

### Improved replacement bound

Use the notation $`S_i,F_i,Z_i,U,V,D`$ of Section 3 of the proof locally in this paragraph, with at most $`2^{w+1}`$ base rows, $`D\le R`$ and width at most $`w`$. Assume the same one-sided comparison on $`S_i`$ with $`R\xi\le1`$. Put

```math
p=(4wD)^{-1},\qquad T=128h^2,\qquad K=4T/p=2048wh^2D .
```

We claim for sufficiently large $`n`$ that

```math
\Pr[V\ge K,\ U\le D]\le e^{-h}.                              \tag{B}
```

The important change is that $`K`$ is linear in $`D`$.

Select alternatives independently with probability $`p`$ as there. For fixed data with $`V\ge K`$, at least $`T`$ witnesses are retained with probability at least $`p/4`$. If also $`U\le D`$, the number of selected indices with successful base tests exceeds $`h`$ with probability at most $`(e/(4wh))^h`$ by a binomial tail. Subtract this probability. Thus the selection yields at least $`T`$ retained witnesses **and** at most $`h`$ selected base successes with probability at least $`p/8`$ for large $`n`$.

For the reverse order of exposure, the chance that any row belongs to over $`h`$ selected replacement sets is at most

```math
2^{w+1}(e/(4wh))^h .
```

On every other selection expose the base rows outside the selected union and use all eligible terms as in Section 3. The resulting fresh tests are independent and the corresponding base tests read each row at most $`h`$ times. If the fresh mean is below $`T/2`$, the fresh upper tail is at most $`e^{-T/8}`$. Otherwise the base mean is at least $`T/8`$, and its probability of at most $`h`$ successes is at most $`e^{-T/(64h)}=e^{-2h}`$ by the read-count bound. Indeed every successful exposed base test implies a selected base success. Adding these three bounds and multiplying by $`8/p`$ gives (B), since $`h=w^2`$ and $`\log(8/p)=O(n)`$.

### Induction

Condition on $`Y`$, the permutations and the already incomplete matrices. The remaining base rows of the direct matrices still have independent uniform marks. On the block of rows to be erased in alternative $`i`$, a width-$`w`$ DNF true at all zeros has a witnessing term with at most $`w`$ negative literals. It survives these random marks with probability at least $`1-w/R\ge1/2`$, regardless of the number of erased rows. Thus (B) applies at the direct layer with $`D=1`$. A satisfied base witness can be broken by at most $`w`$ alternatives by disjointness.

Set $`D_{-1}=1`$ and $`D_j=2048wh^2D_{j-1}`$, starting at $`j=0`$ for this direct step. There are at most $`2+\log_2 n`$ steps including that step, since the left endpoints of the other layers are $`l_n^{2^j}`$ for $`j\ge0`$ up to $`w`$. Consequently

```math
\log_2 D_*\le (2+\log_2 n)(11+5\log_2 w)< n/16
```

eventually, taking the last $`D_j`$ for $`D_*`$. This also verifies the range $`D\le R`$ used in (B).

For clarity, at each step keep the event that every earlier individual row meets its overlap bound, together with the sensitivity bound for any **one fixed** width-$`w`$ DNF. A new label is such a DNF on lower data. There are at most $`2^{w+1}`$ label tests to check. With their bounds in force, a base witness uses at most $`wD_{j-1}`$ affected alternatives. In the base-false case first compare the event of more than $`D_{j-1}`$ successes using common base signs against fair common signs, as in Section 5. The latter allow a fixed lower DNF after fixing those signs. With at most $`D_{j-1}`$ common successes use (B) for the actual replacements. This yields the same upper bounds on failure as there,

```math
b_0=e^{-h},\qquad b_j\le(2^{w+1}+3)b_{j-1}+\xi+e^{-h}.
```

The log size of the common test is $`O(w^2+n(D_{j-1}+1))`$ by listing terms and subsets, within the comparison scale. The overhead in log failure is $`O(w\log n)=o(h)`$. So the final failure is at most $`e^{-h/2}`$ for large $`n`$. Taking a constant test suffices for just the row bounds. This proves the asserted overlap event.

## 4. Advice transfer and the number of accessible bits

For each budget $`Q`$ choose a state maximizing mean success for $`Y`$ on $`B`$. The state may depend on $`B`$ and $`Y`$ and is chosen without knowing $`I`$. On the overlap event, for **any** such choice and each $`x`$, the mean over $`I`$ of the absolute change in success on switching to $`Z`$ is bounded by

```math
2w\sqrt{D_*/R}\le 2^{-2n/5}
```

for large $`n`$. This is the query hybrid of Section 6 applied to the base states, with purifications if necessary. The absolute change in a measurement probability is at most the Euclidean distance of the purified unit vectors. The overlap bound holds pointwise in addresses, so it works even for states chosen using the whole base. Averaging over $`x`$ and using Markov's inequality, this transfer costs less than $`2^{-n/3}`$ simultaneously for all the displayed budgets except with probability $`o(1)`$. We use the success criterion $`Y_x`$ on both sides, even though the completed matrices no longer have truth table $`Y`$.

For fixed completed oracle $`Z=z`$, let $`H_x`$ be the Hermitian contraction on the $`Q`$ qubits whose expectation is the probability of output 1 minus that of output 0. Put $`\epsilon_x=2Y_x-1`$. These signs are independent fair **conditional on $`z`$** by Section 2. The success of any state against $`Y`$, even one knowing $`z`$, is bounded by

```math
\frac12+\frac1{2R}\left\|\sum_x\epsilon_x H_x\right\|.
```

Here is a direct random access estimate. For $`k=\max(n,Q)`$, expand the expected trace of the $`2k`$-th power of the sum. Only words with each index occurring evenly survive. There are at most $`(2k-1)!! R^k`$ such words by pairing positions. Each product has trace of absolute value at most $`2^Q`$ even for noncommuting factors. As the trace of the even power dominates the same power of the norm,

```math
\Pr\left[\left\|\sum_x\epsilon_x H_x\right\|\ge4\sqrt{kR}\ \middle|\ z\right]
 \le\frac{2^Q(2kR)^k}{(16kR)^k}\le4^{-k}.
```

This controls the best possible advice at once. Union bound over the at most $`n`$ budgets. This probability estimate was taken in the unconditional coupled experiment. We now intersect it with the transfer, overlap and base validity events by a union bound, preserving probability $`1-o(1)`$. Thus a valid **base** satisfying (A) exists.

## 5. A single decidable oracle

Freeze that base through $`w`$ and continue at a larger $`n`$ beyond all frozen lengths. No later step can change any earlier test. The search can be made deterministic. Try increasing $`n`$ and enumerate all finite completions through $`w`$ extending the frozen data. Check each sign row for validity using the actual bounded nondeterministic answers in length order, and check (A) against the actual truth table. All these are finite algebraic tests. For a fixed description, optimize over advice by the largest eigenvalue of the average success operator, a finite Hermitian matrix with algebraic entries. One can equivalently test strict positive definiteness of the proposed bound times identity minus this operator. Use any fixed enumeration order and freeze the first success. The existence argument guarantees termination at every stage. Regenerating stages through any requested address decides the oracle. No computational efficiency for this search is claimed.

## Context and small checks

* S. Aaronson, [Limitations of Quantum Advice and One-Way Communication](https://arxiv.org/abs/quant-ph/0402095), gives a quantum advice lower bound for NP relative to an oracle. Here NP is contained in uniform BQP relative to our oracle, so it is the second level that furnishes the obstruction.
* A. Nayak, [Optimal lower bounds for quantum automata and random access codes](https://arxiv.org/abs/quant-ph/9904093), for the random access setting. The moment estimate above is self-contained.
* Running `python3 check_advice.py` enumerates the two-matrix, two-row, two-column direct coupling and compares noncommuting trace moments with even words. See [the output](advice.txt). These finite checks illustrate the marginal and trace calculations. The growing-layer and asymptotic conclusions use the proof above.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
