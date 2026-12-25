# The sharp mapped Padé pass count is 13 of 27 on the worse Hubbard cluster

The exact optimum left open in [#7193](https://github.com/OpenRSI-Foundation/physics-commons/issues/7193), for the family in partial item 3 of #6839 on dev.json. A single type and parameter pair is shared across records, geometries and responses.

The maximum of the smaller of the two joint pass counts is exactly **13/27**. Type $`[0/10]`$ at $`s=-209/217`$, $`c=1755/896`$ attains 13 on each cluster. The sharp worse-cluster d-only maximum is **16/27**. On tilt d alone the maximum is **17/27**. A single interval certificate proves all three upper bounds over all 66 types and the entire parameter rectangle. All lower witnesses use rational arithmetic.

## The three maxima and their witnesses

For each admissible tuple $`(p,q,s,c)`$ let $`D_g`$ be the indices passing the uniform d-wave test on geometry $`g`$, and $`J_g`$ those passing that test and the finite-momentum test on the same instance. The tolerance is the closed 20% relative interval. Use $`T`$ for tilt and $`R`$ for rect. The maxima over the common tuple are

```math
\max\min(|J_T|,|J_R|)=13,\qquad \max\min(|D_T|,|D_R|)=16,\qquad \max |D_T|=17.
```

Input is the fixed-density expansion through order ten with the decimal and singularity conventions of #6839. Each maximum has its own witness. In the table $`x,y`$ are defined below. The last four columns count successes.

| Type | $`x`$ | $`y`$ | $`D_T`$ | $`D_R`$ | $`J_T`$ | $`J_R`$ |
|---|---|---|---|---|---|---|
| $`[0/10]`$ | $`39/256`$ | $`465/256`$ | 15 | 13 | 13 | 13 |
| $`[0/8]`$ | $`25/128`$ | $`111/64`$ | 16 | 16 | 11 | 16 |
| $`[0/10]`$ | $`1364633/8388608`$ | $`22847017/16777216`$ | 17 | 5 | 15 | 5 |

To check the lower bounds set $`s=(1-y)/(1-x)`$ and $`c=6xy/(1-x)`$. For a mapped series $`A`$ with $`A_0>0`$, let $`h_0=1/A_0`$ and $`h_i=-\sum_{k=1}^i A_k h_{i-k}/A_0`$. The $`[0/q]`$ approximant is the reciprocal of the truncation of $`1/A`$ through order $`q`$ by multiplication of the two series. Its normalized system is triangular with nonzero diagonal. Evaluate at one, rejecting a zero sum of the $`h_i`$. The function **witnesses** checks the parameter domain and evaluates every entry and every intersection exactly in rational arithmetic. This lower check is independent of interval sign certification.

## Input and normalization

Let $`f_i`$ denote a response's Taylor coefficients, $`E>0`$ its value at interaction six. The [input file](https://github.com/wjw12/openrsi-series-resummation/blob/fba8c37811a07e0bbe3f1b5dad46887f76405451/dev.json) has SHA-256 575152ea2ebc6d0ec0fcf93237a330c6c829f888836fab2b4febce80c7154620. The [integer inputs](data.txt) give the zero-based original index, channel and $`f_0,\ldots,f_{10},E`$ times five times the LCM of the reduced denominators of that vector. Read decimal numbers exactly and first replace the linear tilt d coefficient by zero as stipulated. A positive common scaling preserves the relative test. The four blocks of 27 are tilt d, rect d, tilt finite momentum and rect finite momentum. Record order is identical between a geometry's two blocks. The optional audit checks every integer against the original file. No response prediction is trained or selected from this table.

## Polynomial coordinates

Let $`w`$ be the root in $`(0,1)`$ where $`U(w)=6`$, with $`U(u)=cu/[(1-u)(1-su)]`$. It exists uniquely since the derivative has positive numerator $`c(1-su^2)`$ and the limit at one is infinite. Put $`x=1-w`$ and $`y=1-sw`$. Then

```math
6xy=c(1-x),\qquad x\leq y\leq 2-x,\qquad x\geq 1/241.
```

The last inequality follows from $`12x\geq (1-x)/20`$. Cover the larger rectangle $`1/256\leq x\leq 1`$, $`0\leq y\leq 2`$, cut at $`y=1`$. Only boxes strictly separated from $`x\leq y\leq 2-x`$ may be pruned. The image of the Euler map is on the shared closed edge.

Set $`u=wz`$. Scaling the series variable by a positive number preserves Padé type and moves the evaluation point to one. In these coordinates the input to the approximant is

```math
A(z)=\sum_{i=0}^{10} f_i\left(\frac{6xy z}{(1-(1-x)z)(1-(1-y)z)}\right)^i\bmod z^{11}.
```

Write $`A_i=[z^i]A`$, with negative subscripts zero. Each $`A_i`$ is symmetric in $`x,y`$ with degree at most $`i`$ separately in each. This follows from the two binomial series, and also gives a second implementation for testing the calculation.

## Two polynomial sign tests suffice

Let $`M`$ have rows indexed by $`i=p+1,\ldots,p+q`$ and columns $`j=0,\ldots,q`$, with entries $`A_{i-j}`$. For $`t=4E/5,6E/5`$ define

```math
D_t=\det\begin{pmatrix} M\\ R_t\end{pmatrix},\qquad (R_t)_j=\sum_{a=0}^{p-j} A_a-t.
```

An empty sum is zero, so the threshold is subtracted from **every** entry. The $`q=0`$ convention is the one-entry determinant.

If the normalized Padé system is nonsingular its denominator vector $`b`$, with $`b_0=1`$, spans the nullspace of $`M`$. The appended row contracted with $`b`$ gives $`P(1)-tQ(1)`$ by truncating the numerator at degree $`p`$. Expansion along that row multiplies this contraction by a fixed nonzero signed minor independent of $`t`$. Therefore the two determinants having the same strict sign proves failure, including when $`Q(1)`$ is negative. If numerator and denominator both vanish at evaluation the strict test cannot hold. More directly, any nonzero denominator vector realizing an in-window value gives a null vector of the augmented matrix for an intermediate threshold. The determinant is affine in the threshold, so equal strict signs exclude this even without a rank assumption. Singular systems and actual poles are already failures by the problem definition. No decision on equality is needed for witnesses and no division by a potentially small Padé denominator occurs.

If the last row uses column $`j`$, the total index in the other rows is $`pq+j`$. The last entry contributes at most $`\max(0,p-j)`$ more to either degree. Thus a common bidegree bound is

```math
D=pq+\max(p,q)\leq30.
```

This holds even at rank drops. It is the reason a finite interpolation step is valid.

## Exact tensor interpolation

Evaluate the two determinants at integer coordinates $`0,\ldots,D`$ on each axis using symmetry and fraction-free elimination on their transposes. The code checks every division for zero remainder. If the first $`q`$ columns are dependent, both determinants vanish. A second calculation uses direct binomial expansion, untransposed rational elimination and evaluation of the Bernstein table at the center of each of the two charts for a witness of every type.

For an interval $`[a/d,b/d]`$ in either orientation put $`X=(a+bz)/(d(1+z))`$. The coefficient of $`z^i`$ in

```math
(-1)^{D-k}{D\choose k}\prod_{0\leq j\leq D,\ j\ne k}\big[(a-dj)+(b-dj)z\big]
```

multiplied by $`D!/{D\choose i}`$ gives the integer transformation from nodal value $`k`$ to Bernstein ordinate $`i`$. Indeed the Lagrange denominator at $`k`$ is $`(-1)^{D-k}k!(D-k)!`$. Substitution and clearing $`(1+z)^D`$ shows that the matrix gives the true Bernstein coefficients times $`(D!)^2 d^D`$. The x chart has $`(a,b,d)=(1,256,256)`$ and the two y charts have $`(1,0,1)`$ and $`(1,2,1)`$. Applying both transforms yields positive common scale $`(D!)^4 256^D`$. No inference from sampling between grid points is involved.

## Box certificate and interval arithmetic

On a closed tensor box the Bernstein basis is nonnegative and sums to one. A strictly positive lower bound on every ordinate, or strictly negative upper bound on every ordinate, is sufficient. A witness proved on an ancestor remains valid on every descendant. Definite opposite signs may discard that record for this box. Unsigned cases are kept alive. Subdivide by the midpoint de Casteljau recurrence on one axis, giving two children with a shared edge. The choice of axis uses relative widths and signs on the Euler edge only for efficiency. A successful non-pruned leaf requires all three count tests below. An unresolved box makes the program fail.

For clarity the C++20 engine stores each ordinate in $`[l,h]2^e`$ with integer endpoints of magnitude at most $`2^{56}`$. Python initializes these by floor and ceiling. To enclose an average, align to the larger exponent, rounding the lower endpoint down and the upper up. Right shifts of signed integers in C++20 give the required floor. Negation converts this to a ceiling. A shift larger than 60 may be replaced by 60 since the rounded bounds on this magnitude range coincide. Add the aligned endpoints, then either reduce the exponent by one or round both endpoints outward on division by two. Thus each operation encloses an exact step. Endpoint sums fit in 58 signed bits. There are at most 31 entries on each axis, recursion checks both coordinate depths and the dyadic comparisons use signed 128-bit temporaries. Even the bound $`512\cdot2^{51+60}`$ fits. No floating point is used in the decision.

Run **python3 -IB check.py**. To verify the source and reconstruct the included [leaf list](cover.txt), run **python3 -IB check.py --audit /path/to/dev.json --write-cover new-cover.txt** with a fresh output name. The audit and export switches are independent. Compare the hash with [output.txt](output.txt). There is no network step in the checker.

Each leaf gives $`p,q,\sigma,a,b,r,j,k,h`$ followed by four nonnegative bit masks in the block order above. The box is
$`x\in[a,b]/(256\cdot 2^r),\qquad y=1+\sigma v,\quad v\in[j,k]/2^h.`$
A set bit identifies a record certified to fail, using zero-based bit positions within that block. For masks $`T_d,R_d,T_q,R_q`$, interpreted as index sets of failures, require
$`|T_d|\geq10,\quad\max(|T_d|,|R_d|)\geq11,\quad\max(|T_d\cup T_q|,|R_d\cup R_q|)\geq14.`$
The union counts an instance only once if both tests fail. These inequalities imply the three upper bounds simultaneously. They may use different worse geometries. A missing block is the empty failure set, a conservative omission. To save work we use all four blocks for $`[0/8]`$ and $`[0/10]`$, the two d blocks for $`[0/4],[0/6],[0/7],[0/9],[1/6],[1/8]`$, and tilt d alone elsewhere. This is a choice of witnesses in the proof, with the same map and Padé type applied to all records in the problem.

Four zero masks denote a strict geometric prune. The two closed roots cover the rectangle. By induction on the generated binary tree no point of either root is missed. The Python driver additionally checks area sums, pruning inequalities, record order and all three mask counts. Regeneration verifies the signs. An area sum alone would be insufficient.

## Cover in the original parameters

Here is also a compact description of a literal box cover in $`(s,c)`$ if desired. It avoids storing a very large uniform grid. For each type split $`s`$ at zero, and on either half and on $`c\in[1/20,100]`$ take intervals of length at most $`2^{-3200}`$ starting at the left endpoint, shortening the last. Assign each product box the witnesses of any leaf containing the image of its lower left corner on the chosen chart. A point on a subdivision edge can use any incident leaf within the chosen chart. There is no pruned leaf containing a physical point.

To verify this whole assignment without enumeration, use the following outward bounds. The largest absolute integer root ordinate has bit length 1237. Every **exact** descendant ordinate has denominator dividing $`2^{30\cdot63}`$ because the maximum total split depth recorded is 63. Thus each scaled polynomial certified by a strict sign has absolute value at least $`2^{-1890}`$ everywhere on that leaf, including the corner image. Each first derivative on its entire root chart is at most $`120\cdot2^{1237}`$ by the Bernstein adjacent-difference formula and the chart widths. Also the derivative of $`6xy-c(1-x)`$ with respect to $`x`$ after substituting $`y=1-s+sx`$ is $`c+6(1-s+2sx)\geq 1/20`$. Implicit differentiation gives $`|\partial_c x|\leq20`$, $`|\partial_s x|\leq30`$, and for $`y`$ the corresponding bounds are 20 and 31. The change in either certified polynomial over the original box is therefore at most

```math
102\cdot120\cdot 2^{1237-3200}<2^{-1890}.
```

This proves the same signs throughout that original box, even when its image crosses a subdivision boundary. Only the much smaller transformed cover needs computation.

## Reproduction and scope

All 66 types finish. 16,229 leaves comprise 936 prunes and 15,293 certified boxes. The leaf list has SHA-256 c7cef883062fbfa8699b322218ec4b41aa04342177e6282ad1abf869f9e62c53. These are optima for a restricted family on exactly the supplied development records. The broader transfer question, fresh samples and noise tests are untouched.

## Context and sources

Xinyi Bai's [#7193](https://github.com/OpenRSI-Foundation/physics-commons/issues/7193) already established item 3 with a 24/27 tilt d bound and identified the exact maximum as open. I credit that priority. Both arguments use affine determinant signs. This proof uses a symmetric bivariate polynomial chart, exact Bernstein interpolation, and distinct-instance masks across channels to establish sharp counts. Jiewen Wang's [problem materials](https://github.com/wjw12/openrsi-series-resummation/tree/fba8c37811a07e0bbe3f1b5dad46887f76405451) provide the data and definitions. The [floating grid](https://github.com/wjw12/openrsi-series-resummation/blob/fba8c37811a07e0bbe3f1b5dad46887f76405451/mapped_pade.txt) reported 12 joint and 13 d-only on the worse cluster. Linked papers supply background.

[Proposal #6839](https://github.com/OpenRSI-Foundation/physics-commons/issues/6839) · [arXiv 2110.05863](https://arxiv.org/abs/2110.05863) · [arXiv 2001.09133](https://arxiv.org/abs/2001.09133)
