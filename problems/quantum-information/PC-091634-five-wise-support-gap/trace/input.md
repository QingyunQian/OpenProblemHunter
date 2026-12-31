# PC-91634 · Manuscript before final editing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This archived input documents development. Read the [final manuscript](../submission/solution.md) for the reviewed statement, attribution, sources and scope.

## 1. A classical theorem and its quantum consequence

Let $p$ be a probability law on eleven ternary coordinates which is uniform on every five-coordinate projection. Write $w_x=729p_x$, let $N$ be the support size, and write $F=\{x:0<w_x<1\}$.

**Theorem.** Every $w_x\le1$. Either $N=729$, or
$$
 N\ge837,\qquad \sum_{x\in F}w_x\ge108,\qquad |F|\ge216 .
$$
Further, inside every slice fixing two coordinates, if $F$ is present it uses all three symbols at some further coordinate, and both its weight and its deficit are at least 12. In a slice fixing one coordinate the corresponding lower bounds are 36.

The weight bound and the characterization of the $729$ case are from Mishra [1]. The unrestricted gap improves the $761$ in [2] and the $785$ in [3], including the latter's $801$ bound for supports with a pair at distance one. The question in [5] about decompositions into arbitrary complex product tensors is separate.

In any orthonormal local product basis a hypothetical AME(11,3) yields such a law by taking squared amplitudes. At $N=729$ every positive atom has weight one and, as recalled below, different support words have distance at least five. Radius-two balls have size $1+22+4\binom{11}{2}=243$ and partition the entire space. By Delsarte–Goethals uniqueness [4], coordinate and local symbol permutations take this code to the ternary Golay code. They preserve the AME property. Mishra's theorem excluding arbitrary phases on that code [1] then removes the exceptional case. Thus **at least 837 nonzero coefficients are necessary in every such basis**, using [1,4] for this last implication. The new classical theorem does not need either external exclusion. It cannot itself exclude 729 since the classical Golay law exists.

## 2. Saturated and intermediate words

For each word $y$ the moment identity
$$
 \sum_x w_x Q(d(x,y))=Q(0),\qquad
 Q(j)=(j-5)(j-6)(j-8)(j-9)(11-j)
 \tag{1}
$$
holds for Hamming distance $d$. Indeed the moments through degree five equal those of a binomial variable with parameters $11,2/3$, since each product of up to five distinct mismatch indicators has the independent expectation. The binomial sum multiplied by $729$ is $23760=Q(0)$. Nonnegativity at integer distances gives $w_y\le1$, and if $w_y=1$, every other positive word is at distance in $\{5,6,8,9,11\}$. Call such a $y$ saturated.

Inside a slice fixing $j\le5$ symbols denote by $M,D$ respectively the sums over the intermediate words in that slice of $w_x,1-w_x$. Both are integers since the total weight of the slice is $729/3^j$ and every other positive word is saturated. This remains true on fixing up to $t=5-j$ more coordinates.

We use the following version of the integral marginal argument of [2]. If there is any intermediate word, then
$$
 M\ge2^t,\qquad D\ge2^t. \tag{2}
$$
For $t=0$ this follows from positive integrality. Otherwise some remaining coordinate must split the intermediate words into at least two nonempty classes, since even one such word alone cannot sum to a positive integer. Apply induction separately in each class and add.

## 3. Two fixed coordinates

Fix a slice with $j=2$ containing intermediate words. Its total weight is $81$ and the conditional law on the nine remaining positions is three-wise uniform. Here $M,D\ge8$. We show that it is impossible for the intermediate words to lie in a binary box, meaning at most two symbols at each remaining position.

Suppose they do lie in such a box. No position is constant on these words. Otherwise fix that constant, leaving a two-wise uniform slice of total weight $27$ in eight positions. Choose one omitted letter in each position and let $R$ count matches to these letters. Its mean is $8/3$ and variance $16/9$. For a nonnegative count of mean $\mu>0$ and variance $v$, Cauchy–Schwarz gives $\Pr(R=0)\le v/(v+\mu^2)$. The total weight with $R=0$ is thus at most $27/5$, less than $M\ge8$. This proves that each of the nine positions uses exactly two symbols. In each of the two classes the intermediate weight is at least four by (2).

Let $z$ be the word of nine omitted symbols and now let $R$ count matches to $z$ in the original two-fixed slice. Write $b_j$ for the total weight at $R=j$. Thus $b_0\ge M\ge8$ and the $b_j$ for $j>0$ count saturated words. Also $b_0$ is integral by subtraction.

For **any** saturated word $y$ in this slice the weight at distance nine from $y$ is exactly two. Indeed apply
$$
 U(j)=-(j-5)(j-6)(j-8)
$$
to distance from $y$. The three-wise binomial moment gives a total of $216$. By (1) this equals $U(0)+U(9)b=240-12b$, where $b$ is the distance-nine weight. This proves the assertion. A saturated $y$ with $R=9$ would have all intermediate words at distance nine. With $R=8$ the other intermediate letter at the exceptional coordinate already contributes at least four at distance nine. Both cases are impossible. At $R=7$ at most one saturated word is possible since any two lie within distance two of $z$, hence within four of each other.

Finally apply the degree-three polynomial
$$
 V(j)=(j-2)(j-3)(6-j)
$$
to $R$, which has the first three moments of $\operatorname{Bin}(9,1/3)$. The result is
$$
 270=36b_0+10b_1+4b_4+6b_5-20b_7 .
$$
Since $b_0\ge8$ and $b_7\le1$, this forces $b_7=1$, $b_0=8$ and $10b_1+4b_4+6b_5=2$, already impossible for nonnegative integers. Thus the binary box cannot occur.

At a coordinate using all three symbols, each of the three children contributes at least four to both totals by (2). This yields $M,D\ge12$ in every two-fixed slice meeting $F$.

## 4. Propagation to the whole law

In a one-fixed slice containing intermediate words, (2) gives $M\ge16$. If every remaining coordinate used at most two symbols on those words, choose one omitted symbol per position. Let $Z_i$ equal $1$ on a match and $-1/2$ otherwise. The monomials $\prod_{i\in S} Z_i$ for $|S|\le2$ are mutually orthogonal under the conditional law by four-wise uniformity, with second moments $2^{-|S|}$. Put
$$
 B=\sum_{|S|\le2}(-1)^{|S|}\prod_{i\in S}Z_i.
$$
Then $\mathbb E B^2=1+10/2+45/4=69/4$, and $B=69/4$ on the box. Its total weight is at most $243\cdot4/69<16$, a contradiction. A three-symbol split therefore exists and gives $M,D\ge3\cdot12=36$.

If $F$ is nonempty globally, select any one-fixed slice containing an intermediate word. Its three-symbol split also gives a coordinate taking all three values on $F$ globally. The three one-fixed slices for this coordinate each contribute at least $36$. Thus $M,D\ge108$ globally, $|F|=M+D\ge216$ and $N=729+D\ge837$. If $F$ is empty every positive atom is saturated and $N=729$. This proves the theorem.
