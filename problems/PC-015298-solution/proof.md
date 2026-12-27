# A single reflection oracle separating approximate counting from all finite QMA stacks

**Theorem.** In the promise-oracle convention of the question's source there exists a family of unitaries $`O`$ such that a two-count decision restriction of quantum approximate counting relative to $`O`$ is outside every fixed finite stack of QMA decision oracles relative to $`O`$.

The reflection problem, concentration idea and decision-extension convention are from [On the complexity of unique quantum witnesses and quantum approximate counting](https://arxiv.org/abs/2410.23811), especially Definition 2.14, Lemma 2.18 and Section 4.2. That paper gives a depth-two separation. We use a uniform estimate for ordinary QMA with arbitrary fixed side gates, then construct simultaneous decision extensions bottom up.

## 1. Model and a two-count problem

A decision oracle for a promise problem may be completed arbitrarily outside the promise. A forced YES or NO for the calling verifier must hold with the corresponding acceptance guarantee for **every** permitted completion. In particular a completion of a lower table can be fixed before maximizing over witnesses at the next level. Calls to a completed table can be coherent. We allow the raw quantum oracle at every level. Witness lengths, circuit sizes and query string lengths are polynomially bounded at each fixed level, and the gaps are at least inverse polynomial. This includes the usual constant-gap circuit satisfiability formulation. We allow arbitrary other gates independent of the raw block currently being varied, with no cost restriction needed on their descriptions in the estimate of Section 2.

For each $`n\ge 2`$ put

```math
N=2^n,\qquad r=2^{\lfloor n/2\rfloor}.
```

The block at $`n`$ supplies a controlled reflection $`I\oplus(I-2P)`$ on a control and $`n`$ qubits, for an orthogonal projection $`P`$ of rank $`r`$ or $`2r`$. A Hadamard on the control before and after the call, starting at zero and accepting on one, has accepting operator $`P`$ on the witness. Take $`a=3/4`$, $`b=1/4`$, $`\epsilon=1/5`$. Both counts in the problem are the rank, and the allowed intervals are disjoint. Use the unary decision problem of recognizing the larger count on these circuits. The finitely many shorter lengths can be fixed arbitrarily.

## 2. Uniform rank insensitivity of a single verifier

Fix a verifier, with $`w`$ witness qubits, using the varied block $`T`$ times. Everything else is fixed. Write $`M(P)`$ for its accepting operator and

```math
f(P)=\|M(P)\|,\qquad m_j=\mathbb E_{\operatorname{rank}P=j} f(P)
```

with the invariant probability on rank-$`j`$ projectors. The following assertion is uniform over the verifier and fixed gates within any given polynomial bounds on $`T,w,1/g`$ with $`0<g\le1`$.

```math
|m_{2r}-m_r|<g \quad\text{for all sufficiently large }n. \tag{1}
```


First a hybrid over the $`T`$ calls gives Lipschitz constant at most $`4T`$ in Hilbert–Schmidt distance. For each witness the vector difference per hybrid step is bounded by $`2\|P-Q\|_{\rm op}`$, the probability difference costs at most twice the vector distance, and maximization preserves the bound. Ancillas and coherent controls do not change it. Thus the Grassmannian concentration inequality (e.g. Lemma 2.18 of the cited paper, with absolute constants) gives

```math
\Pr_j(|f-m_j|\ge t)\le C\exp(-cNt^2/(T+1)^2). \tag{2}
```

Ranks zero and $`N`$ are deterministic.

We also have, for $`0\le i\le j<N`$,

```math
m_i\le m_j+4T\sqrt{(j-i)/(N-i)}. \tag{3}
```

Indeed extend the Haar $`i`$-space by a uniformly random orthogonal $`(j-i)`$-space, obtaining a Haar $`j`$-space. Keep the old optimal witness in the new computation. The old prequery states conditional on the old space are independent of the extension. The conditional expected squared norm of the projection of each query on the added space is at most $`(j-i)/(N-i)`$ by unitary invariance. The same bound holds with controls by restricting to their active sector. Hybridize with old prefixes, use Cauchy–Schwarz, and then optimize the new witness. This proves (3). In particular $`m_r-m_{2r}<g`$ for large $`n`$.

Assume for a contradiction $`m_{2r}\ge m_r+g`$. Set $`A=m_r+g/3`$, $`B=m_r+2g/3`$, $`L=w+1`$, $`\eta=2^{-22L}`$. For all $`j\le r`$, (3) gives $`m_j\le m_r+g/12`$ for large $`n`$. By (2) we have

```math
\Pr_j(f>A)\le\eta\quad(0\le j\le r),\qquad
 \Pr_{2r}(f<B)\le\eta.
```

This step supplies the **whole lower interval** needed below.

Let $`H(x)`$ be the probability that the empirical mean of $`h`$ independent Bernoulli trials of parameter $`x`$ is at least $`(A+B)/2`$. It is a polynomial of degree at most $`h`$, valued in $`[0,1]`$ on $`[0,1]`$. By Hoeffding's bound take $`h=O((L+1)/g^2)`$ so that $`H\le\eta`$ on $`[0,A]`$ and $`H\ge1-\eta`$ on $`[B,1]`$. Define

```math
p(j)=2^{-w}\mathbb E_j\operatorname{Tr} H(M(P)).
```

The spectral theorem gives

```math
0\le p(j)\le1\quad(0\le j\le N),\qquad
 p(j)\le 2\eta\quad(j\le r),\qquad
 p(2r)\ge 2^{-w}(1-\eta)^2>2^{-L}. \tag{4}
```

This is a scalar polynomial filter on the spectrum. There is no assumption that the prover supplies independent witnesses.

On integer arguments $`p`$ agrees with a real polynomial of degree $`D\le2Th`$, taking a constant polynomial for zero calls. In fact the entries of $`M`$ are polynomials of degree at most $`2T`$ in the entries of $`P`$ and their conjugates by multiplying the circuit and its adjoint. Choose a Haar basis and put the projector on a uniform subset of $`j`$ basis vectors. For each fixed basis, the normalized trace is a polynomial of degree at most $`2Th`$ in Boolean membership indicators. Multilinearize it. The expectation of a degree-$`s`$ monomial is $`(j)_s/(N)_s`$ for falling factorials. Averaging the coefficients over bases leaves the degree bound intact.

Here is an explicit contradiction to (4). Write $`M_0=\max_{[0,N]}|p|`$. Markov's polynomial inequality gives $`\|p'\|_\infty\le 2D^2M_0/N`$. Comparing to a nearest integer gives $`M_0\le1+D^2M_0/N`$, hence $`M_0\le2`$. Iterating the derivative bound gives Taylor coefficient bounds

```math
|[x^j]p|\le 2(2D^2/N)^j.
```

On $`[0,2r]`$ its truncation $`q`$ through degree $`L`$ differs from $`p`$ by at most $`4(4D^2r/N)^{L+1}\le\eta`$ for all sufficiently large $`n`$, since $`D`$ is polynomial and $`r/N`$ exponentially small.

Interpolate $`q`$ on the $`L+1`$ distinct nodes $`x_i=\lfloor ir/L\rfloor`$, $`0\le i\le L`$. The separations are at least $`|i-j|r/(2L)`$ since $`r\ge2L`$. At $`2r`$ the sum of absolute Lagrange weights is at most

```math
\sum_{i=0}^L \frac{(4L)^L}{i!(L-i)!}
 =\frac{(8L)^L}{L!}\le(8e)^L.
```

Thus $`|p(2r)|\le\eta+3\eta(8e)^L<2^{-L}`$, contradicting (4). This proves (1).

## 3. Simultaneous tables through any fixed depth

Fix a proposed uniform stack and its polynomial clocks, and a large input $`1^n`$. All raw blocks other than the one at $`n`$ are fixed. List, down to the bottom level, all possible classical strings in the query registers, including all basis strings in coherent calls. Bound the length at each stage by composition of the polynomial bounds. At fixed depth all needed sizes are polynomial in $`n`$ and at most $`2^{\mathrm{poly}(n)}`$ verifier instances are needed in total. Use one entry per oracle and string, even across repeated calls. Include the top instance in the list. Fixed syntactic answers to malformed strings can simply be retained.

Construct deterministic bits from bottom to top **before** sampling either rank. At a given entry freeze all earlier tables to their constructed bits. Its computation is now an ordinary QMA verifier with fixed side gates. In particular, even an exponentially long table defines a fixed unitary for a coherent lookup. If the entry has completeness and soundness thresholds $`c>s`$, assign bit one if its rank-$`r`$ mean is at least $`(c+s)/2`$ and zero otherwise. Apply the same rule at the top.

Let $`\Delta`$ be a common inverse-polynomial lower bound on the gaps. By (1) with $`g=\Delta/8`$ the two means at every entry differ by less than $`\Delta/8`$. By (2) and a union bound, for each rank separately there exist projectors at which all the frozen computations lie within $`\Delta/8`$ of their respective means. Indeed the failure bound is at most

```math
2^{\mathrm{poly}(n)} C\exp(-2^n/\mathrm{poly}(n))=o(1).
```

No independence between the entries is used.

At either chosen projector each bit is compatible with the computation under the fixed lower tables. A one has acceptance strictly above $`s`$, a zero strictly below $`c`$. Inductively these tables are legitimate partial choices of extensions of the actual promise oracles. At the bottom this is exactly the gap rule. At a higher level, an opposite forced answer would have to hold in particular under these legal lower completions, which the acceptance bound excludes. Answers outside the finite query sets may be completed consistently in any allowed way. The same argument applies if some lower problems have narrower promise domains. Only the obligations on their promised strings are needed.

Consequently the common bit at the top precludes a correct forced answer at one of the two ranks. This argument never approximates a discontinuous decision oracle by a low-degree polynomial. The rank estimate is applied only after earlier tables have become fixed gates.

## 4. A single oracle

Enumerate uniform finite-depth candidates with polynomial clocks and gap bounds, over all finite depths. For each candidate take $`n`$ larger than all previously fixed block indices, sufficiently large for the bounds above. Fix standard allowed blocks for all other as yet unspecified lengths up to the maximum that can enter the recursive computation, including coherent calls. Choose the block at $`n`$ giving the failure in Section 3.

All computations that certified compatibility of the chosen finite tables now use permanently fixed raw blocks. Thus the obstruction persists after later choices. For a formulation in terms of arbitrary promise subproblems, in the final oracle either a proposed lower verifier is invalid on its claimed promise or every forced bit is respected by these same finite choices, by the same induction. There is no need to make off-promise choices part of the raw oracle. Fill any leftover lengths with standard blocks. Each candidate fails somewhere, while the two-count problem remains the one-query spectral counting instance of Section 1. This proves the claim simultaneously for all fixed depths.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
