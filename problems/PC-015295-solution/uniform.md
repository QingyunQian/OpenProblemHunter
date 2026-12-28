# A linear number of scalar comparisons and an exact phase count

This strengthens the [recognition bound](proof.md) and gives an independent evaluation algorithm on the positive side. The category may vary between instances. The recognition test needs fewer than four bounded-size comparisons per scalar table entry on average, hence $`O(|A|^3)`$ comparisons in total after the fusion test. The additional evaluation algorithm is polynomial in the explicit presentation and the explicit network sizes. Its output consists of integer counts for a specified root of unity and a factored common scalar.

## A chain of subgroups

Let $`f`$ be any of the extracted nonzero tables on $`V=A^r`$. Put

```math
b(h,x)=\frac{f(x+h)f(0)}{f(x)f(h)}.
```

This expression is symmetric and $`b(h,0)=1`$. The criterion in the main proof asks that it be a bicharacter.

Build $`0=H_0<H_1<\cdots<H_l=V`$ by adjoining one generator $`g_i`$ at a time. At step $`i`$ check the equations below.

```math
b(g_i,x+g_j)=b(g_i,x)b(g_i,g_j)
 \quad (1\le j\le i,\ x\in H_j).
\tag{1}
```

In particular the domain of $`x`$ is the subgroup at step **$`j`$**. Cancel and clear denominators as in the main proof. A failure supplies the same eight-entry obstruction at $`(x,g_i,g_j)`$, valid for the unrestricted criterion. All the tests are necessary.

To see sufficiency, first note a character test. A function $`u`$ with $`u(0)=1`$ on $`H_i`$ is a character if for each $`j\le i`$ it satisfies $`u(x+g_j)=u(x)u(g_j)`$ on $`H_j`$. Indeed, given multiplicativity on $`H_{j-1}`$, write the two arguments as $`a+kg_j`$ and $`a'+k'g_j`$ with $`a,a'\in H_{j-1}`$ and nonnegative integers $`k,k'`$. Iterate the recurrence from $`a,a'`$ and from $`a+a'`$ for $`k,k'`$ and $`k+k'`$ steps respectively. This gives multiplicativity on $`H_j`$, including sums crossing the end of a cyclic quotient. The same proof extends a character by a single step if its recurrence holds on the larger subgroup.

Induct on $`i`$ to prove that $`b`$ is a bicharacter on $`H_i`$. By the character test $`b(g_i,\cdot)`$ is a character there. If $`h\in H_{i-1}`$, then on $`H_i`$

```math
\frac{b(h,x+g_i)}{b(h,x)}
=\frac{b(g_i,x+h)}{b(g_i,x)}=b(g_i,h)=b(h,g_i).
```

The single-step extension therefore gives the assertion for $`b(h,\cdot)`$ as well. Finally, if $`b(h,\cdot)`$ and $`b(k,\cdot)`$ are characters there, then

```math
b(h+k,x)=b(h,x)\frac{b(k,x+h)}{b(k,h)}=b(h,x)b(k,x).
```

This closes the assertion under sums and gives it for the whole subgroup. Symmetry gives both arguments.

Successive orders at least double, so

```math
\sum_{i=1}^l\sum_{j=1}^i |H_j| < 4|V|.
```

The empty chain also satisfies this bound. Try single-coordinate generators by scanning the given labels. When adjoining one, enumerate translates of the old subgroup up to the first return, testing membership by a Boolean array indexed by label tuples. Keeping all the lists takes linear space in $`|V|`$. For bounded positive arity the construction, including the tests' group operations, takes $`O(|V|)`$ table lookups. Scalars require no tests. This counts exact comparisons and table operations, not bit operations on large input coefficients. The bit argument of the main proof still applies.

## Evaluation with variable pointed data

Suppose the tests pass. Let $`s=|A|`$ and $`M=2s`$. Use $`\zeta=\exp(2\pi i/M)`$. For a table normalized to $`Q=f/f(0)`$, the identity

```math
1=Q(sx)=Q(x)^s b(x,x)^{s(s-1)/2},\qquad b(x,x)^s=1
```

implies $`Q(x)^M=1`$. Convert these ratios to exponents by testing against the $`M`$ explicit powers of $`\zeta`$. This is polynomial even for separately encoded algebraic numbers since $`\zeta`$ can be specified as a distinguished root of $`X^M-1`$, with powers identified by angular order. Distinct roots have separation at least $`4/M`$ for $`M\ge2`$, so polynomial precision suffices to give isolating data for the desired roots. Each equality still uses only a bounded number of algebraic inputs in addition to a root of degree at most $`M`$. This conversion is only for evaluation.

Reject incompatible sorts by returning zero. Discard singleton variables and account separately for unused variables. On the $`n`$ remaining object variables all supports are homogeneous equations over $`A`$ by the diagram description. The common support is a subgroup $`H`$ of $`A^n`$, and the normalized exponent $`q:H\to\mathbb Z/M`$ is obtained by adding table exponents. We have $`q(0)=0`$ and

```math
\beta(u,v)=q(u+v)-q(u)-q(v)
```

is biadditive. We will output

```math
N_j=\#\{x\in H:q(x)=j\},\qquad
 Z=C\sum_{j=0}^{M-1}N_j\zeta^j .
```

Here $`C`$ is the product of the removed $`f(0)`$ factors, singleton scalar weights and unused-variable factors with their actual multiplicities. It is returned as an exact product, retaining any prescribed global normalizations as their defining algebraic expressions. No expansion into a field containing all input numbers is claimed. Reduction of the integer polynomial modulo the cyclotomic polynomial of order $`M`$ also decides vanishing of the normalized sum. One may construct the latter modulus by successive exact division of $`X^d-1`$ by the cyclotomic polynomials of proper divisors, for $`d\mid M`$ in increasing order. The coefficients have polynomial bit length by the unit-circle bound on the roots.

### Imposing one support equation

Write $`R=\mathbb Z/M`$. Maintain a surjection $`F:R^h\to H_{\rm current}`$ by listing images of basis vectors, together with the order of the image group. Initially take all nonidentity labels in each coordinate separately, with initial order $`s^n`$. This works because $`M`$ annihilates $`A`$. For a new row $`\lambda:A^n\to A`$ let $`w_i=\lambda F(e_i)`$ and $`W_i=\langle w_1,\ldots,w_i\rangle`$. Tabulate $`W_i`$ with one expression in the $`w_j`$ for every element. If $`d_i`$ is the least positive integer with $`d_i w_i\in W_{i-1}`$, write

```math
d_i w_i=\sum_{j<i} c_{ij} w_j,\qquad
 v_i=d_i e_i-\sum_{j<i}c_{ij}e_j.
```

The next table is the disjoint union of $`W_{i-1}+kw_i`$ for $`0\le k<d_i`$. All these tables have size at most $`s`$.

The $`v_i`$ generate $`\ker(\lambda F)`$ over $`R`$. In a relation take the highest remaining coordinate $`i`$ and use an integer representative. It must be divisible by $`d_i`$ on passing to $`W_i/W_{i-1}`$. This is well defined since $`d_i\mid M`$. Subtract the corresponding multiple of $`v_i`$ and descend. Thus we may replace the columns by $`F(v_i)`$ and divide the image order by $`|W_h|`$. This keeps at most $`n(s-1)`$ columns throughout, even with repeated or redundant equations. At the end we know $`|H|`$ and a free module mapping onto $`H`$.

### Counting the lifted exponents

Let $`Q_0=q\circ F`$. Factor the small explicit integer $`M`$ by trial division. By the Chinese remainder theorem it suffices to count $`Q_0\bmod P`$ on $`(\mathbb Z/P)^h`$ for each exact prime power $`P=p^a`$ dividing $`M`$. Indeed primary components of coprime orders pair to zero by biadditivity. On each other component the polar form modulo $`P`$ is zero, so the reduction is additive there and vanishes by coprimality. Thus even arbitrary integer lifts of the $`P`$-coordinates give the right $`P`$-value. In particular the local routines can use the original table oracle.

In one primary component use the polar matrix in the current basis. Its entries are obtained by three exponent evaluations each. If it vanishes, the phase is additive and each remaining basis direction can be counted separately. Otherwise let $`d=p^v<P`$ correspond to the least valuation of any entry.

* If a diagonal entry attains it, use that single direction as a block.
* Otherwise use the two directions of an off-diagonal entry attaining it. After dividing this block by $`d`$, both diagonal entries are divisible by $`p`$ and the off-diagonal is a unit. Its determinant is a unit modulo $`P/d`$, also when $`p=2`$.

In both cases divide the cross column for any remaining vector by $`d`$ and solve against the divided block modulo $`P/d`$. Subtract that combination of block vectors from the remaining vector. This shear is invertible modulo $`P`$ and kills the cross column modulo $`P`$. Repeating in the complement gives mutually orthogonal blocks of size at most two. There is no need to divide the phase by two or to identify it with a homogeneous polynomial.

Across these blocks the exponent adds. Evaluate it directly on at most $`P^2`$ tuples per block, then convolve the integer histograms cyclically modulo $`P`$. Write $`L_P`$ for the resulting counts, with a unit mass at zero for rank zero. Finally

```math
N_j=\frac{|H|}{M^h}\prod_{P} L_P(j\bmod P).
```

The product counts exactly the lifts of all assignments of exponent $`j`$ by the Chinese remainder theorem. Each fiber of $`F`$ has cardinality $`M^h/|H|`$, which proves the division is exact. All counts have $`O(1+h\log M+n\log s)`$ bits and every loop is polynomial in the explicit sizes. In particular the table tests followed by this algorithm are uniform in the promised presentations.

For comparison, [Cai, Chen, Lipton and Lu](https://arxiv.org/abs/1005.2632) give polynomial evaluation of quadratic polynomial exponential sums even with a binary modulus. Here the modulus is bounded by twice the explicit alphabet size. This permits direct block enumeration and returns the whole histogram, starting from support equations and a phase given by tables.

## Reproduction

Run `python3 -B quadratic.py` and then `python3 -B uniform.py` in this directory. The [second program](uniform.py) accepts extracted scalar tables for recognition and homogeneous constraints with a normalized exponent oracle for counting. It does not translate category diagrams or implement algebraic root isolation. The checks in [check.txt](check.txt) are supplementary to the proofs.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
