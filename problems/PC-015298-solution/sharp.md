# Sharp query order for two Haar ranks and almost-sure separation

This supplement proves a quantitative version of the rank estimate and a random-oracle version of the separation. It can replace the estimates and diagonalization of the [main paper](proof.md). The two ranks are **exact**, and the probability statements concern Haar subspaces.

Use the controlled reflection model of Section 1 there, ambient dimension $`N`$, and the convention of correctness for every legal completion of a promise oracle. A table entry stands for a verifier on one classical input to a decision oracle. A coherent address includes all possible basis strings. Include the top instance among the entries and take the full recursive closure down to the raw oracle, with one entry for each pair of oracle and string. We assume a finite acyclic dependence between levels. Count the number of entries $`M`$ before looking at the unknown subspace. All gates other than calls to this reflection and to the listed lower decisions may be arbitrary fixed gates independent of the subspace.

**Theorem.** Set $`a_0=2^{-36}`$. Let $`8r\le N`$ with $`r`$ sufficiently large. Suppose every entry has gap at least $`\Delta\in(0,1]`$, uses at most $`w`$ witness qubits and makes at most $`T`$ direct queries to the varied block, where

```math
w+1\le a_0 r,\qquad \log M\le a_0 r,\qquad
 T\le a_0\Delta\sqrt{N/r}.
 \tag{1}
```

All logarithms without a subscript are natural. One can fix one bit per entry, the same bits for both ranks, independently of the random projector. At either rank $`r`$ or $`2r`$, with probability at least $`1-e^{-r}`$ over the projector these bits are simultaneously compatible with all promises, in the sense made precise in Section 4. In particular at one of the ranks the probability of a correct forced decision distinguishing the two ranks is at most $`e^{-r}`$.

At constant gap and within the first two budgets the $`\sqrt{N/r}`$ query order is optimal. Under the analogous size bounds at each large length, even towers of growing finite depth fail infinitely often for almost every oracle obtained by independent fair rank choices and independent conditional Haar samples. In particular this gives a single random oracle separating quantum approximate counting from all fixed finite uniform QMA stacks.

The corresponding witness-or-query tradeoff for set-size estimation with a Boolean membership oracle is due to [Aaronson, Kothari, Kretschmer and Thaler](https://arxiv.org/abs/1904.08914). See also [Nirkhe](https://arxiv.org/abs/2611.21994). Even a worst-case lower bound on diagonal projectors would leave the simultaneous coherent decision tables to handle. The argument here supplies concentration at both exact ranks and a common table. The reflection formulation and depth-two precedent are from [Anshu, Haferkamp, Hwang and Nguyen](https://arxiv.org/abs/2410.23811).

## 1. Two intervals of ranks

Fix a single entry after freezing the lower decision tables. Write $`P`$ for the varied projector, $`V(P)`$ for the accepting operator, $`f(P)=\|V(P)\|`$ and $`m_j`$ for its rank-$`j`$ Haar mean. We show

```math
|m_{2r}-m_r|<g,\qquad g=\Delta/8 .
 \tag{2}
```

An entry without queries is immediate. Let $`t`$ be its positive number of queries. By the hybrid argument in the main proof, $`f`$ is $`4t`$-Lipschitz in Hilbert–Schmidt distance. The map $`U\mapsto UP_0U^*`$ is 2-Lipschitz in that metric. Applying [Meckes and Meckes, Corollary 17](https://arxiv.org/pdf/1210.2681#page=13) to $`f(UP_0U^*)`$ and its negative gives

```math
\Pr_j\{|f-m_j|\ge z\}
 \le 2\exp\!\left(-Nz^2/(768t^2)\right).
 \tag{3}
```

In particular at $`z=g/4=\Delta/32`$ this is at most $`2e^{-100r}`$ by (1).

For $`0\le i\le j\le4r`$ we have

```math
m_i\le m_j+4t\sqrt{\frac{j-i}{N-i}}
       \le m_j+12a_0\Delta\le m_j+g/12 .
 \tag{4}
```

For completeness, extend the random $`i`$-space by a conditionally uniform $`(j-i)`$-space in its orthogonal complement. Evaluate the old optimal witness in both circuits. On each old prequery state the mean squared norm on the added space is at most $`(j-i)/(N-i)`$, also with controls. Hybridizing with old prefixes, Cauchy–Schwarz and final optimization for the larger space give the first inequality. A measurable choice of the old optimum is possible by projecting the first basis vector with nonzero projection onto the top eigenspace and normalizing.

This rules out $`m_r-m_{2r}\ge g`$. Suppose $`m_{2r}-m_r\ge g`$ and set

```math
A=m_r+g/3,\qquad B=m_r+2g/3,\qquad L=w+1,\qquad \eta=2^{-24L}.
```

Equations (3) and (4) give

```math
\Pr_j(f>A)\le\eta\quad (0\le j\le r),\qquad
 \Pr_j(f<B)\le\eta\quad(2r\le j\le4r).
 \tag{5}
```

The two intervals come from applying the same one-sided inequality once with $`j=r`$ and once with $`i=2r`$.

## 2. A low-degree cutoff and a continuum of mean ranks

We need a real polynomial filter $`H`$ with $`0\le H\le1`$ on $`[0,1]`$, error at most $`\eta`$ relative to zero on $`[0,A]`$ and to one on $`[B,1]`$, and degree at most $`257L\cdot12\pi/g`$. Here is an explicit construction.

Write $`x=(1+\cos\theta)/2`$. On the circle convolve the indicator of $`x\ge (A+B)/2`$ with the Fejér kernel

```math
F_\ell(u)=\frac1\ell\left|\sum_{j=0}^{\ell-1}e^{iju}\right|^2,
 \qquad \ell=\lceil12\pi/g\rceil ,
```

using $`du/(2\pi)`$. This nonnegative kernel has integral one by orthogonality. For $`0<|u|\le\pi`$, the geometric sum gives $`F_\ell(u)\le\pi^2/(\ell u^2)`$. The kernel mass outside $`|u|<g/3`$ is at most $`3\pi/(\ell g)\le1/4`$. In either target interval the angular distance to the opposite region is at least $`g/3`$ by the derivative bound $`|dx/d\theta|\le1/2`$. Thus the convolution is at most $`1/4`$ or at least $`3/4`$ respectively. It is an even trigonometric polynomial, hence a polynomial in $`x`$ of degree at most $`\ell-1`$. Compose it with the scalar majority probability of $`256L+1`$ independent Bernoulli trials. Hoeffding's inequality gives error at most $`e^{-(256L+1)/8}<\eta`$, with the claimed degree. The filter is applied formally by spectral calculus, so no independent quantum witnesses are assumed.

Take a Haar basis in the ambient space. Include each basis vector independently with probability $`x/N`$, for $`0\le x\le N`$, and take $`P`$ to project onto the included vectors. Define

```math
R(x)=\mathbb E\big[2^{-w'}\operatorname{Tr}H(V(P))\big],
```

where $`w'\le w`$ is the actual number of witness qubits. For each basis the entries of $`V`$ are polynomials of degree at most $`2t`$ in the Boolean inclusion variables, by the circuit and its adjoint. After multilinearization a monomial with $`s`$ distinct variables has expectation $`(x/N)^s`$. Consequently $`R`$ is a real polynomial of degree

```math
D\le 2t\deg H\le 200000 a_0 L\sqrt{N/r},\qquad
 0\le R(x)\le1\quad (0\le x\le N).
 \tag{6}
```

The continuous range bound comes directly from sampling. This avoids any loss from extending bounds on an integer grid when the degree is large.

Conditional on rank $`j`$, the space has the Haar law at $`j`$. For $`x\le r/2`$, the binomial rank exceeds $`r`$ with probability at most $`e^{-r/6}`$ by a Chernoff bound at $`x=r/2`$ and monotonicity. For $`x=3r`$, it leaves $`[2r,4r]`$ with probability at most $`2e^{-r/9}`$. Both bounds are at most $`\eta`$ for large $`r`$ by (1). On the low event in (5) where $`f\le A`$, every eigenvalue contributes at most $`\eta`$. On the high event where $`f\ge B`$, at least one contributes at least $`1-\eta`$. Thus

```math
R(x)\le3\eta\quad(0\le x\le r/2),\qquad
 R(3r)\ge 2^{-w}(1-\eta)^3>2^{-L}.
 \tag{7}
```


## 3. Keeping the factorial in the endpoint bound

For a degree-$`D`$ real polynomial $`R`$ bounded in absolute value by one on $`[0,N]`$,

```math
|[x^s]R|\le \frac{(4D^2/N)^s}{(2s)!}\qquad(1\le s\le D).
 \tag{8}
```

Here are details of the endpoint version of the Markov brothers inequality. When $`D>0`$ interpolate $`Q(y)=R(N(1-y)/2)`$ at $`y_i=\cos(i\pi/D)`$, $`0\le i\le D`$. The cardinal polynomial for $`y_i`$ at $`1+z`$ has coefficients of sign $`(-1)^i`$ or zero, since each factor in its numerator is $`1-y_j+z`$ and the denominator has $`i`$ negative factors. Therefore the largest possible absolute coefficient at each power of $`z`$ is attained by data $`(-1)^i`$. These are precisely the data of the Chebyshev polynomial $`C_D(\cos\theta)=\cos(D\theta)`$. Differentiating its differential equation

```math
(1-y^2)C_D''-y C_D'+D^2 C_D=0
```

at 1 gives $`(2s-1) C_D^{(s)}(1)=(D^2-(s-1)^2) C_D^{(s-1)}(1)`$. Since $`C_D(1)=1`$, rescaling by $`(2/N)^s/s!`$ gives (8).

For $`0\le x\le3r`$ and $`s\ge L+1`$, the magnitude of term $`s`$ in the Taylor series of $`R`$ at zero is at most

```math
\frac{(12 D^2r/N)^s}{(2s)!}
 \le\left(\frac{3e^2D^2r}{s^2N}\right)^s
 \le\left(27(200000a_0)^2\right)^s
 \le 2^{-30s}.
```

Thus truncating through degree $`L`$ gives a polynomial $`q`$ with error at most $`\eta`$. Interpolate $`q`$ at $`x_i=ir/(2L)`$ for $`0\le i\le L`$. The sum of absolute interpolation weights at $`3r`$ is at most

```math
\sum_{i=0}^L\frac{(6L)^L}{i!(L-i)!}
 =\frac{(12L)^L}{L!}\le(12e)^L .
```

By (7), $`|q(x_i)|\le4\eta`$. Hence $`R(3r)\le\eta(1+4(12e)^L)<2^{-L}`$, the contradiction proving (2). The factorial in (8) cancels both powers of $`L`$ in the degree-squared estimate at the truncation index.

## 4. Simultaneous choices and sharpness

Proceed from the bottom of the tower. At each entry use the already chosen lower tables as fixed gates. If the completeness and soundness thresholds are $`c>s`$, assign 1 when $`m_r\ge(c+s)/2`$, and 0 otherwise. Retain any syntactically prescribed defaults. All choices are made without sampling the rank or projector.

For either rank, except with probability at most $`2M e^{-100r}\le e^{-r}`$, (3) gives simultaneous deviation at most $`\Delta/32`$ from the respective means. With (2) this puts every optimal acceptance within $`\Delta/8+\Delta/32<\Delta/2`$ of the rank-$`r`$ mean. Each selected 1 therefore has acceptance strictly above $`s`$ and each selected 0 has acceptance strictly below $`c`$, in its computation under the selected lower tables.

At the bottom no opposite bit can be forced. Inductively, on a promised input at the next level an opposite answer would have to obey its gap guarantee for every legal lower completion, in particular an extension of the already chosen lower bits. This is impossible. On an unpromised input the proposed bit is allowed. This checks compatibility, including consistency on repeated inputs and addresses in coherent superposition. The top bit excludes a forced opposite decision. Since the correct decisions differ at the two ranks, one rank has probability at most $`e^{-r}`$ of correct forced decision. The argument uses only the number of entries in the full closure, with no extra depth loss.

Conversely start with a maximally entangled state of dimension $`N`$ on each side. The one-query test on the first half using the controlled reflection has probability $`p=\operatorname{rank}(P)/N`$ of success. Apply [Brassard, Høyer, Mosca and Tapp, Theorem 12](https://arxiv.org/pdf/quant-ph/0005055#page=19). With probability at least $`8/\pi^2`$ the estimation error is at most

```math
2\pi\sqrt{p(1-p)}/m+\pi^2/m^2
```

using $`O(m)`$ queries, since the test and its inverse each use one reflection and success is indicated by a known flag. Extra controls can be combined with the supplied control by computing their conjunction. Taking $`m`$ to be the smallest power of two at least $`64\sqrt{N/r}`$ makes the bound strictly below $`r/(2N)`$ at both ranks. This proves optimal order for constant gap in the stated witness and table regime.

## 5. Almost every independent sequence of blocks suffices

For each $`n`$ take $`N=2^n`$ and, for instance, $`r=2^{\lfloor n/2\rfloor}`$, ignoring finitely many small lengths. Choose a fair bit independently at each length and a conditionally Haar subspace of the indicated rank, independently across blocks. Given the rank bit the distribution can be realized by conjugating the standard projection by an independent Haar unitary. The counting problem is the unary decision restriction of Section 1 of the main paper.

Fix one uniform candidate with finite syntactic query closure at each length and eventual bounds (1). This includes any fixed polynomially clocked finite QMA stack. At each sufficiently large $`n`$ let $`b(n)\ge n`$ be a deterministic upper bound on all block indices entering the full closure. Fix every raw block up to $`b(n)`$ other than $`n`$. The preceding construction now gives the top bit and lower tentative tables as functions of these fixed blocks. In particular, the top bit is independent of the fair rank bit at $`n`$ conditionally on the other blocks.

Consider the following event depending only on the first $`b(n)`$ blocks. Either the tentative top bit agrees with the required answer or at least one of the frozen computations violates the simultaneous deviation condition. This event is measurable. Circuit optima for fixed lower tables are continuous functions of the finite raw gates, the rank means are integrals of bounded functions, and the recursion makes finitely many threshold comparisons. Even when the actual promise domains depend on other lengths, this finite event is **necessary** for correctness of a valid tower by Section 4. Its conditional probability is at most $`1/2+e^{-r}`$.

Choose $`n_1,n_2,\ldots`$ with $`n_{i+1}>b(n_i)`$ and all these bounds at most $`3/4`$. All earlier necessary events are measurable in the blocks held fixed at the next step. Consequently the probability of their joint occurrence on any $`k`$ successive selected lengths is at most $`(3/4)^k`$ by repeated conditioning. Taking a countable union over starting indices proves failure infinitely often almost surely for any valid candidate. One can take the intersection of these probability-one sets over all uniform descriptions with clocks. This avoids assuming that successes at different lengths are independent or that an off-promise convention is specified globally.

The choice $`r=2^{\lfloor n/3\rfloor}`$ gives another useful scaling. At constant gap it simultaneously permits small constant multiples of $`2^{n/3}`$ for witness length, direct reflection queries per entry, and the logarithm of the total number of entries. The theorem imposes these bounds on the **entire** recursive computation in the sense of (1). A growing-depth stack whose closure exceeds them is outside this claim.

## Finite checks

Run `python3 rankcheck.py` with Python 3.10 or later and assertions enabled. [The program](rankcheck.py) checks endpoint coefficients by a separate Chebyshev recurrence, interpolation weights and rational constant estimates. It expands the entire binomial mixture for an explicit two-query accepting matrix in dimension 16 over every subset of a fixed basis. The majority-of-three filter attains the degree bound 12. See [the recorded output](rankcheck.txt). The continuum estimates, Haar concentration and almost-sure conclusion use the proof above.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
