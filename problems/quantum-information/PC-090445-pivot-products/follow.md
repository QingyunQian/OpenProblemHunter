# Direct line corrections with arbitrary sparse output maps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This strengthens [the rectangular case of the product bound](proof.md#4-direct-computation-of-a-rectangular-line-correction) for both fixed and growing numbers of factors. It allows **any output map of bounded column weight**, including projections that discard arbitrarily many coordinates. The former assumption of a sparse left inverse for that map disappears. We require bounded row as well as column weights of the forward factors. We also give a weaker input assumption and explain how to choose the first endpoint pivots so the full correction in the cited Tanner construction has a sparse right inverse on its input side.

## Statement

Use the short-solution property from (1) of the main note,

$$
      |z|\le\delta n\quad\Longrightarrow\quad |z|\le C|Mz|,
$$

for an $n$ by $n$ matrix $M$ with bounded column weights. Consider

$$
      Y=M^{-1} W=S+P D^{-1} Q,\qquad D=F_1\cdots F_t .
$$

Assume the following bounds are uniform as $n\to\infty$.

* $W,S,P,Q$ have bounded column weights. The internal dimension of $D$ is at most $D_* n$ for a constant $D_*$, and $t$ is bounded.
* Each $F_j$ is invertible, with bounded row and column weights. Up to independent row and column permutations it is a direct sum of blocks of the two types in the main note. The type 1 inverse column bound is $u=o(n)$. Type 2 uses abelian 2-kernels of uniformly bounded exponent and uniformly bounded column weights of the inverse on the quotient.
* The matrix $M P D^{-1}$ has bounded column weights.

**Theorem.** Under these conditions $\|P D^{-1}\|_c$ and $\|Y\|_c$ are bounded. Consequently no such realization can give the Tanner correction $M^{-1}W_f$ or $M^{-1}(W_0\ W_f)$ of Section 1 in the main note.

The third hypothesis follows, for instance, if $(Q\ D)$ has a right inverse of bounded column weight. Indeed

$$
          M P D^{-1}(Q\ D)=(W+M S\ \ M P)
$$

has bounded column weights. This suffices whenever $Q$ alone has such a right inverse. We do not assert any of these input conditions for an arbitrary choice of internal circuit wires.

## Random detection for sparse equations

In this section $F$ is a single group block, with row weights at most $s$. Work with a **row** $a$ satisfying $|a F|\le l$ for a fixed $l$. As in the main note let $A$ be the normal abelian kernel of exponent dividing $E=2^e$. Choose $k$ independent uniform homomorphisms $A\to\mathbb Z/E$ and let $V_k$ be their common kernel. Put $Z_k=|\pi_{V_k}a|$, where projections are parities on the cosets $gV_k$ within each register. For a sequence of such choices the weights $Z_k$ are nondecreasing.

**Lemma.** For every fixed integer $B\ge1$ there is a fixed $K=K(B,s,l,E)$ such that

$$
            \mathbb E Z_K\le B \quad\Longrightarrow\quad |a|\le 2B .
$$

The statement is uniform in the group and the number of registers.

Moreover one may take $K=O(1+\log(B+s+l))$ with an absolute constant.

**Proof.** Take $k\ge2$ with $(2sB+l)^2 2^{-k}<1/4$. Fix $\eta>0$ so small that $6\eta<1$ and $(1+6Bk)\eta<1/4$. For instance take the least allowed $k$ and $\eta=1/(8+48Bk)$. Put $T=\lceil16B/\eta\rceil$, choose the least $k_0\ge1$ for which $T^2 2^{-k_0}<\eta/16$, and take $K=k_0+k$. These choices have the asserted logarithmic bound.

To see why a short prefix suffices, rotate the $K$ characters by an independent uniform invertible matrix over $\mathbb Z/E$. This does not change their joint law, the final kernel, or $Z_K$. For any fixed nonzero difference in the joint image, the chance that rotation kills its first $k_0$ coordinates is at most $2^{-k_0}$. Indeed factor out the largest common power of two and reduce the remaining vector modulo two. The reduction of the rotation is uniform in the binary general linear group, since every invertible binary matrix lifts (its determinant is odd). The nonzero binary vector becomes uniform among nonzero vectors, and the probability is bounded by $(2^k-1)/(2^K-1)$.

If $\mathbb E Z_K\le B$, the probability that $Z_K>T$ is at most $\eta/16$. Otherwise condition on the final occupied cells before rotation. Unless two of at most $T$ cells in the same register and $A$-coset collide upon taking the first $k_0$ outputs, all occupied cells remain distinct in that prefix. Empty cells in parity do not affect the coarsening. Hence
$$
       \Pr[Z_{k_0}< Z_K]\le \eta/16+T^2 2^{-k_0}<\eta/4 .
$$
Since the rotated law is unchanged, we can use the original independent characters. With positive probability their prefix has weight at most $2B$ and conditional probability of strict increase over the last $k$ characters less than $\eta$. Indeed Markov's inequality bounds the two bad probabilities by $1/2$ and $1/4$.

Fix this prefix, with kernel $U$, and let $m\le2B$ be its weight. Fresh characters restrict to independent uniform characters of $U$. To justify uniformity, a character to $\mathbb Z/E$ extends from a subgroup $U$ to $A$. To adjoin $v$, let $p$ be the order of its class modulo $U$. The element $p v$ is killed by $E/p$, so the prescribed value of $p v$ is divisible by $p$ in $\mathbb Z/E$. Choose any $p$th preimage as the assigned value of $v$. This makes an extension to the enlarged subgroup. Iterating proves surjectivity of restriction, hence uniformity.

An unchanged refinement has exactly one odd cell over each occupied prefix cell. For exponent two there is a simple recovery. Place a point in each occupied prefix cell at the XOR of the original coordinates there, just as in Lemma 1 of the main note. The resulting row $a'$ has the same refinement as $a$ whenever its weight is unchanged. For general $E$ the following argument replaces this recovery.

In one occupied cell fix an origin. For a character $\chi$ of $U$, define $f(\chi)$ to be its value relative to the origin on the unique odd subcell if this exists, and zero otherwise. On two independent uniform characters $\chi,\psi$ one has

$$
      \Pr[f(\chi+\psi)\ne f(\chi)+f(\psi)]\le\eta ,
$$

because the joint refinement fails to retain its weight with probability below $\eta$. We give the short linearity-test argument to avoid relying on a quantitative stability theorem. For fixed $x$ let $g(x)$ be the most probable value of $f(x+y)-f(y)$ for uniform $y$. For independent $y,z$, applying the preceding test to $(x+y,z-y)$ and $(y,z-y)$ shows that the values using $y,z$ agree with probability at least $1-2\eta$. Thus the most probable value has probability at least $1-2\eta$. The identity

$$
 f(x+w+y)-f(y)=[f(x+w+y)-f(w+y)]+[f(w+y)-f(y)]
$$

gives $g(x+w)=g(x)+g(w)$, since the three differences attain their respective modes together with probability at least $1-6\eta>0$. Also $\Pr_x[f(x)\ne g(x)]\le3\eta$ by comparison with the original test using a random $y$. By cyclic decomposition this additive $g$ is evaluation at an element of $U$, as in the main note. Use this element relative to the origin to define the point of $a'$ in that cell.

In the next $k$ independent characters, the probability of a strict increase or any failure of $f=g$ on the $m$ chosen cells and these characters is at most $(1+3mk)\eta<1/4$. Outside this event, $a'$ and $a$ have identical refined projections. The residual $(a'+a)F$ has weight at most $2sB+l$. If nonzero, the probability of any collision among its positions in a prefix cell under the same refinement is below $1/4$ by the union bound. The two desired events must overlap. This is impossible, since equality of the row projections implies equality after multiplying by $F$. To check this last point, the binary matrix summing over right translations by $V$ is symmetric, commutes with $F$, and repeats each cell parity exactly $|V|$ times. Thus $a'=a$ by invertibility, proving the lemma. $\square$

## Propagation through one factor

Let $P_0$ be an $n$ by $m$ matrix, $m\le D_*n$, with $\|P_0\|_c\le c_0$. For one allowed factor $F$ let $R=P_0F^{-1}$ and assume $\|M R\|_c\le c_1$, with $c_0,c_1$ fixed. We claim $\|R\|_c$ is bounded. Absorb any permutations into the coordinates. Every column of $R$ of weight at most $\delta n$ has weight at most $C c_1$. Suppose some column has weight above $\delta n$ along a subsequence. Its block cannot have type 1 by $c_0u=o(n)$. Pass to this single type 2 block, restricting $P_0,R,F$ to its relevant columns and input or output coordinates. Write $m$ now for the block size.

Its quotient dimension $q$ must tend to infinity, since the last support bound in Section 3 of the main note gives $\|F^{-1}\|_c\le q E^{2s q}$ for $s$ bounding both forward row and column weights. In particular $|A|=m/q=o(n)$. For any fixed $K$ and any kernel $V$ of $K$ characters, its log-index in $A$ is at most $eK$. By the extended Lemma 2, each column of $R N_V$ has weight at most

$$
             c_0 b(2+sb)^{(E-1)eK}|A|=o(n).
$$

Here $N_V$ denotes the binary right-translation sum, and $b$ is the quotient inverse bound. The estimate is uniform at fixed $K$. The short-solution property gives

$$
             \|R N_V\|_c\le C c_1 |V|.
$$

Count the entries of this matrix by rows instead. Each parity on a row is repeated $|V|$ times, giving

$$
              \sum_{i=1}^n |\pi_V R_{i,*}|\le C c_1 m
                        \le C c_1 D_* n .                       \tag{5}
$$

Fix an integer $l>4 c_0 D_*/\delta$. Fewer than $\delta n/4$ rows of $P_0$ have weight above $l$ by its column bound. Fix an integer $B>4 C c_1 D_*/\delta$ and use the $K$ from the random detection lemma. By averaging (5), fewer than $\delta n/4$ rows of $R$ have expected projected weight above $B$. Therefore our heavy column meets at least $\delta n/2$ rows $a$ with $|a F|\le l$ and $|a|\le2B$.

Use a fresh common random kernel of $K$ characters. For each of these rows the distinguished coordinate in our heavy column survives in parity unless some other one of at most $2B-1$ positions coalesces with it. This has probability at most $(2B-1)2^{-K}<1/2$, by separation in $A$. Linearity of expectation therefore gives a column of $R N_V$ of expected weight at least $\delta n/4$. This contradicts the uniform $o(n)$ probe bound, proving the claim.

To prove the theorem start with $P_0=P$ and successively multiply by $F_t^{-1},F_{t-1}^{-1},\ldots,F_1^{-1}$. At each step the image under $M$ of the current product is $M P D^{-1}$ multiplied by a prefix of the forward factors, so has bounded column weight. The one-factor claim applies inductively. There are only a bounded number of steps. This gives $\|P D^{-1}\|_c=O(1)$ and hence $\|Y\|_c=O(1)$.

### Allowing a growing number of factors

For the Tanner application suppose the type 1 bound is $n^{1-\epsilon}$ with fixed $\epsilon>0$, the row and column bound on the forward factors is $s\ge2$, and all context bounds, including $\|M P D^{-1}\|_c$, stay fixed. Then

$$
                       t=\Omega(\log\log n).
$$

To see this, one may take $c_1=\max(1,\|M P D^{-1}\|_c)s^t$ and $c_0=\max(\|P\|_c,Cc_1)$ throughout the induction. Once a column of weight above $\delta n$ has been ruled out, the output bound of that step is $Cc_1$, independent of the input bound. Thus $B,l$ in the one-factor proof can be chosen $2^{O(t+1)}$. The rotated-prefix argument gives $K=O(t+1)$, so the multiplier $c_0 b(2+sb)^{(E-1)eK}$ is at most $2^{O(t+1)}$.

If the asserted lower bound fails, pass to a subsequence with $t=o(\log\log n)$. For $q\le c\log n$ with sufficiently small fixed $c$, the inverse column bound $q E^{2s q}\le n^{1/2}$ rules out a heavy column even after multiplication by $P_0$. The same is true in type 1. For larger $q$ the probe bound is at most
$$
             c_0 b(2+sb)^{(E-1)eK}\frac{D_*n}{c\log n}=o(n).
$$
All estimates, including the contradiction from the heavy column, hold uniformly at every step. They give $\|Y\|_c\le\|S\|_c+Cc_1\|Q\|_c=o(n)$, contradicting the linear column weights of the Tanner correction. If all type 2 blocks have $q\ge h_*$ with $h_*\to\infty$, the identical argument using $D_*n/h_*$ gives $\Omega(\min\{\log n,\log h_*\})$ by contradiction along a subsequence with $t=o(\min\{\log n,\log h_*\})$. For type 1 alone it gives $\Omega(\log n)$.

## Making the input split available on the full Tanner line

The local matrices in [Zhu, Lin, Zheng and Wang, Lemma 3.3 and §4.2](https://arxiv.org/pdf/2612.26879v1#page=10) can be selected so that the first pivot set $I$ is a common column basis of $F$ and $F\sigma$. Here $\sigma$ is their fixed-point-free label involution. For even $r$ choose $I$ consisting of $r/2$ pairs. For odd $r$ choose $(r-1)/2$ pairs and one element of another pair.

For a uniform binary $r$ by $\Delta$ matrix the even case has success probability $\prod_{j=1}^r(1-2^{-j})$ because $I$ is invariant. In the odd case the shared $r-1$ columns must be independent, then both remaining columns must avoid their span. This has probability $\frac14\prod_{j=2}^r(1-2^{-j})$. Both probabilities are bounded below by positive constants independent of $r$. The choices can be required for both independent local matrices. The needed rank and product-expansion events hold with probability tending to one by the random-matrix argument of that lemma and its Appendix B.3, so one can impose these additional events simultaneously. This is a choice within the construction, without a claim for every fixed local matrix.

Use $I$ first, then choose the second pivots by elimination on the augmented stack, which has full row rank. In the notation of the paper's Eq. (18),

$$
            W_0=(F\sigma)_I\,\operatorname{diag}(L_{s_i}:i\in I)\,F_I^{-1}
$$

with identity factors on the group addresses implicit. Its inverse has column weight at most $r^2$. The same statement holds for the other orientation. Thus $W=(W_0\ W_f)$ has a bounded-column-weight right inverse by using only its first input register. In particular the new theorem applies to a proposed computation with $Q=W$, arbitrary bounded-column-weight output projection $P$, and a sparse bypass $S$. It also applies if $Q$ is the identity on the actual input coordinates.

There is a second useful consequence. When $W_0$ is invertible, adding $Y(u,0)$ with $u=W_0^{-1}x$ realizes an adder for $M^{-1}x$. Both $W_0$ and $W_0^{-1}$ have constant-depth in-place CNOT circuits, being products of local changes of basis and a permutation. The unused free input register here is initialized to zero. This statement concerns adders. It does not turn an arbitrary adder into a product of sparse-forward inverse factors.

## Remaining gap

The input condition can still fail for a sparse injection into a larger computation followed by an output projection. The proof does not control general clean-workspace circuits or a product of arbitrary inverse adders. In particular the number of factors in this theorem is not a lower bound on the number of gates in the Clifford model of PC-90445.
