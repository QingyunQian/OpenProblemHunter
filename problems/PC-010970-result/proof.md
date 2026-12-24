# A ten-qubit extreme ray of the subadditivity cone violates the hypergraph inequality by one bit after grouping

Whole existence question. A ten-qubit graph state gives a stabilizer-realizable extreme ray at K = 9. A local five-qubit encoding produces further examples at K = 9 + 4m.

Under a specified six-block grouping, the positive and negative sides of the five-party hypergraph inequality are 18 and 19 bits. Among 2,621 tight subadditivity rows I give a 510 by 510 minor of determinant 512. The ambient dimension is 511.

## Theorem

There is a stabilizer-realizable extreme ray of $`\mathrm{SAC}_9`$ whose coarse graining to five parties and a purifier is outside the hypergraph entropy cone. Entropies below are in bits. The violation persists along an infinite family of stabilizer-realizable extreme rays with $`K=9+4m`$, $`m\ge0`$.

## 1. A concrete pure state

Use vertices $`0,\ldots,9`$ with vertex 0 the fine purifier. Prepare $`|+\rangle^{\otimes10}`$ and apply one controlled-Z gate for each of these twelve unordered edges,

```math
(0,3),(0,8),(1,2),(1,6),(2,7),(2,8),
 (3,4),(4,7),(5,6),(5,8),(7,9),(8,9).
```

This is a graph stabilizer state with independent generators $`X_j\prod_{l\sim j}Z_l`$. The reduced state on vertices 1 through 9 is a stabilizer mixed state. With $`\Gamma`$ the binary symmetric adjacency matrix, put

```math
s(T)=\operatorname{rank}_{\mathbb F_2}\Gamma_{T,\bar T}.
```

Indeed a generator product specified by a binary vector $`x`$ has support the union of the supports of $`x`$ and $`\Gamma x`$. The subgroup supported inside $`T`$ therefore has dimension $`|T|-s(T)`$. Partial trace of the group-averaged stabilizer projector retains exactly these products. The normalized restriction is proportional to a projector of rank $`2^{s(T)}`$, proving the formula for the entropy. In particular $`s(T)=s(\bar T)`$.

## 2. Extremality over the reals

Use bit $`j`$ for vertex $`j`$. Index the unordered complementary bipartitions by

```math
r(T)=\min(\mathrm{mask}(T),1023-\mathrm{mask}(T)).
```

Discard index zero. These are exactly 511 coordinates, a permutation of the ordinary nonempty nine-party coordinates by purity. The use of the high bit for the indexing convention does not change which physical system is called the purifier.

For nonempty disjoint masks $`a,b`$, the row is

```math
L(a,b)=e_{r(a)}+e_{r(b)}-e_{r(a\cup b)},\qquad e_0=0.
```

Enumerate once with $`a<b`$. The number of inequalities is $`(3^{10}-2\cdot2^{10}+1)/2=28501`$. Of these, 2621 vanish on $`s`$. Here is an independently reproducible rank certificate.

* [basis.tsv](basis.tsv) contains 510 pairs of decimal masks in row order, with no header. For every pair the two masks are disjoint and $`s(a)+s(b)=s(a\cup b)`$.
* Keep columns 2 through 511 in increasing order, thus omitting only the column for the bipartition represented by $`\{0\}`$. For the listed rows the determinant is **512**.
* [minor.py](minor.py) checks the determinant by rational elimination, computing each entropy independently by counting the image of a binary linear map. [check.py](check.py) instead computes binary cut ranks, cross-checks by counting all stabilizers and extracts independent rows modulo three. The modular rank is 510. Full rank over a prime field for this integer minor implies full rank over the rationals and reals.

For clarity the short algorithm reproducing the modular certificate is also given below. Normalize each new pivot to one and retain its original pair in the file. All additions and subtractions during reduction are modulo three.

~~~
for a = 1,...,1022:
    b = 1023 XOR a
    while b > a:
        if s[a] + s[b] == s[a OR b]:
            row = L(a,b)
            while row is nonzero:
                j = largest nonzero column
                if there is no pivot at j:
                    save row / row[j] as pivot j
                    record (a,b)
                    break
                row = row - row[j] * pivot[j]
        b = (b-1) AND (1023 XOR a)
~~~

This proves extremality directly. If $`s=x+y`$ with $`x,y`$ in the subadditivity cone, every tight row has nonnegative value on each summand and zero on their sum. Both summands therefore lie in the kernel of the 510 independent rows. Since $`s`$ is nonzero this kernel is exactly its span. The inequality for a singleton and its complement implies nonnegative singleton entropy. As $`s(\{0\})=1`$, both coefficients are nonnegative. No strong subadditivity rows or constraints on graph states have been used to certify extremality.

## 3. Coarse graining

Send $`\{1,2\}`$ to $`A`$, $`\{3,4\}`$ to $`B`$, $`\{5,6\}`$ to $`C`$, $`\{7\}`$ to $`D`$, $`\{8\}`$ to $`E`$, and $`\{0,9\}`$ to the coarse purifier. The six masks are $`6,24,96,128,256,513`$ respectively. This map is surjective and preserves the designation of vertex 0.

| Positive term | Entropy | Negative term | Entropy |
|---|---:|---|---:|
| BD | 2 | AB | 4 |
| CE | 2 | AC | 2 |
| ABC | 3 | BE | 3 |
| ABE | 4 | CD | 3 |
| ACD | 2 | ABCD | 3 |
| BCDE | 3 | | |

Doubling the ACD and AB terms as required gives

```math
(2+2+3+4+2\cdot2+3)-(2\cdot4+2+3+3+3)=-1.
```

This uses exactly the card's inequality, displayed as (4.4) in the arXiv version of the paper on the hypergraph gap. The obstruction is present after grouping an extreme ray, beyond just finding a stabilizer state with a negative value.

## 4. A substitution preserving fine extremality

This part is not needed for the finite witness. In a pure qubit stabilizer example on an extreme ray, replace a maximally mixed one-qubit party $`v`$ by five new parties using the perfect five-qubit code. Choose a Clifford encoding. For an explicit stabilizer use $`XZZXI, IXZZX, XIXZZ, ZXIXZ`$ with the usual fivefold logical $`X`$ and $`Z`$. These four generators commute, are independent and the fifteen one-site Pauli errors have distinct nonzero syndromes, as also checked by the certificate. Thus every nonidentity Pauli of weight at most two anticommutes with some generator. Its compression to the code space vanishes. This identifies every marginal on at most two new sites as maximally mixed and independent of all external parties, for every encoded input.

Write $`B`$ for the new block, $`R`$ for all old parties except $`v`$ including the purifier, and $`X\subseteq R`$. The entropy on $`X\cup T`$, $`T\subseteq B`$, is $`s(X)+|T|`$ if $`|T|\le2`$. Otherwise use the complementary set, which has at most two new sites. Keeping the new block together recovers the old entropy vector.

Let $`y`$ be any real assignment satisfying all the new tight subadditivity equalities, in pure-state coordinates. Restrict it to unions that keep $`B`$ whole to obtain the old tight equalities, hence a multiple $`c s`$ of the old vector by extremality (for the base witness this is precisely the rank result). Put $`w_i=y(\{i\})`$ for $`i\in B`$. The tight rows just exhibited imply

```math
y(X\cup T)=c s(X)+\sum_{i\in T}w_i,\qquad |T|\le2.
```

For three new sites $`T`$ the entropy is three, since the complementary side has $`s(R)+2=3`$. It therefore saturates additivity into singletons. By complementing,

```math
\sum_{i\in T}w_i=c+\sum_{i\in B\setminus T}w_i \qquad(|T|=3).
```

Comparing triples with two common entries forces all five weights equal, and then each equals $`c`$. Thus every coordinate of $`y`$ is fixed by this one scalar. This establishes the same one-dimensional kernel at the next step. The argument iterates since new singletons are maximally mixed. Map each replacement block to the coarse party of its parent. All coarse entropies remain fixed while each substitution increases $`K`$ by four.

## Reproduction

Run Python 3.10 or later with the standard library. From this directory run the two commands below and compare with [output.txt](output.txt) and [minor.txt](minor.txt).

~~~
python3 -IB check.py
python3 -IB minor.py
~~~

## Context and sources

Bao, Cheng, Hernández-Cuenca and Su give the inequality and six-qubit violations. The coarse-graining question is raised in arXiv:2312.04074. The survey of extreme rays at K = 6 in arXiv:2412.15364 reports no violation. The additional point here is the simultaneous certificate of fine-scale subadditivity extremality, stabilizer realization and coarse-scale violation. I found no previous Commons submission for this problem.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10970) · [arXiv 2312.04074](https://arxiv.org/abs/2312.04074) · [arXiv 2412.15364](https://arxiv.org/abs/2412.15364) · [arXiv 2006.16292](https://arxiv.org/abs/2006.16292) · [arXiv quant-ph/9602019](https://arxiv.org/abs/quant-ph/9602019)
