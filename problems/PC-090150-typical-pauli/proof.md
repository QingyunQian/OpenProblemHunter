# A deterministic gap above one half for almost all graph states

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026

Partial result on [PC-90150](https://github.com/OpenRSI-Foundation/physics-commons/issues/1680), posed by Xinglang Zhang and Zhiqing Cui following [Li, Wu, Li and Zhu](https://arxiv.org/pdf/2612.17315v1). All binary vector spaces below are over $\mathbb F_2$.

## 1. Guarantee

There is a deterministic polynomial bit-time algorithm on simple graphs with $n\ge2$ vertices. It outputs a list of at most $Cn$ Pauli settings with rational probabilities, together with a success or failure flag, for an absolute $C$. Every success certifies
$$
                       \nu\ge 51/100.
$$
For a uniformly random labeled graph $G(n,1/2)$ the probability of failure is $\exp(-\Omega(n))$ or smaller. **The only randomness in this probability is the input graph.** Even on failure the construction still has $\nu\ge(1-1/280)/2$. The algorithm does not test exponentially many syndromes.

The result also holds simultaneously for all graphs obtained from one uniform random graph by changing at most $o(n/\log n)$ edges, except on an event of probability $\exp(-\Omega(n))$. Here the edit budget is any fixed sequence of that order. Indeed the number of possible sets of edits is $\exp(o(n))$ and each fixed set of flips preserves the uniform distribution.

[Li et al., Propositions 2 and 3](https://arxiv.org/pdf/2612.17315v1) give a randomized polynomial-time construction reaching the optimum $2/3$ on typical graphs and a deterministic general construction approaching $1/2$ from below. [Zhang and Cui, #2044](https://github.com/OpenRSI-Foundation/physics-commons/issues/2044) beat half deterministically under a low-weight pivot criterion. Their [Section 5](https://github.com/DelicateNorman/pc-90150/blob/ff18f5ccbd28fb61699df8a592a7d28057d81265/proof.md) shows that a uniform random graph almost surely fails that criterion for any fixed parameters. We cover this typical regime by a different argument. The all-input requirement in PC-90150 remains open.

## 2. Five primary checks and one target

Write $A$ for the adjacency matrix, $g(x)=(x,Ax)$ for a stabilizer with its sign suppressed, and $g_i(x)$ for its two local bits. A measurement reads the check with the correct stabilizer sign as required in the problem. A syndrome $w$ is rejected if one readable check has $w^T x=1$.

For a primary label $x$, all compatible second labels form the space
$$
 V_x=\{y:\ \det(g_i(x),g_i(y))=0\text{ for every }i\}
      =\ker(\operatorname{diag}(Ax)+\operatorname{diag}(x)A).
$$
Indeed two nonzero binary pairs with zero determinant are equal. For $y\in V_x$, a setting reads both labels by using the nonzero local pair where present, defaulting to $X$ on sites where both vanish. We use one such pair per setting. The entire space $V_x$ need not be readable in one setting.

Use an $\epsilon$-biased multiset in $4n$ bits for $\epsilon=1/280$, meaning that the mean of every nonconstant linear sign has absolute value at most $\epsilon$. Write an entry as an $n\times3$ matrix $X$ and a target column $z\in\mathbb F_2^n$. The multiset is independent of $A$. Section 3 gives its deterministic construction and a common translation. Use the five fixed directions
$$
 {\cal D}=\{e_1,e_2,e_1+e_2,e_3,e_1+e_3\}\subset\mathbb F_2^3.
$$
For each entry test by elimination whether
$$
                        \sum_{a\in{\cal D}} V_{Xa}=\mathbb F_2^n.       \tag{1}
$$
When it holds, solve $z=\sum_a y_a$ with $y_a\in V_{Xa}$. Otherwise use $y_a=0$ for that entry and mark failure. Use fixed pivot and free-variable conventions. Output the five settings for $(Xa,y_a)$ for each entry, with the uniform distribution on occurrences. Equal settings are merged by adding their counts and dividing by the total. All probabilities are rational. The flag is success if every test (1) passed.

For any $w\ne0$, each primary check alone gives mean rejection at least $(1-\epsilon)/2$, since $w^TXa$ is a nonzero linear form. On a successful input, consider also the event
$$
                         w^TX=0,\qquad w^Tz=1 .
$$
These are four independent affine conditions. Its probability is at least $1/16-\epsilon$ by expanding the four indicators in linear signs. On this event none of the five primaries rejects, while at least one of the five secondaries must reject since they sum to $z$. Thus the total rejection probability is at least
$$
 \frac{1-\epsilon}{2}+\frac15\left(\frac1{16}-\epsilon\right)
   =\frac{51}{100}.                                                   \tag{2}
$$
This is simultaneous for all syndromes. It remains to establish that the rank tests usually pass.

## 3. Preparing the list before seeing the graph

For clarity we specify the small-bias ingredient from [Zhang and Cui, Section 4](https://github.com/DelicateNorman/pc-90150/blob/ff18f5ccbd28fb61699df8a592a7d28057d81265/proof.md) with dimension $D=4n$. Write $\eta=\epsilon/2$ and choose the smallest integer $b\ge1$ with $q=2^b\ge\lceil D/b\rceil/\eta$. Read a padded $D$-bit message as coefficients of a polynomial of degree below $\lceil D/b\rceil$ over $\mathbb F_q$. A nonzero message vanishes at a fraction less than $\eta$ of the evaluation points. A field basis can be found by trying monic binary polynomials and trial division, in polynomial time since $b=O(\log D)$.

For each evaluation apply the same binary inner code on $b$ bits. Choose $M=\lceil16(b+1)/\eta^2\rceil$ columns one at a time, minimizing
$$
 \sum_{v\ne0}(R^{S_v}+R^{-S_v}),\qquad R=1+\eta/2,
$$
where $S_v$ is the running sum of the signs of the parities on $v$. Try all $q$ columns, breaking ties lexicographically. Averaging over the candidate column multiplies the potential by $(R+R^{-1})/2\le\exp(\eta^2/8)$. The final potential is at most $2q\exp(M\eta^2/8)<R^{M\eta}$ using $\log R\ge\eta/4$. This gives inner bias below $\eta$. One can instead take every binary column once if $q\le M$. Composing inner columns with evaluations yields binary columns in $D$ bits by linearity with bias at most $2\eta$ and length $O(qb)=O_\epsilon(n)$ by minimality of $b$. The potential computations use rationals of polynomial bit size.

**A balanced translation.** Translate all $X$ by a common $n\times3$ matrix $T$, leaving $z$ unchanged. Signs only change by fixed factors. For all sufficiently large $n$ we can ensure, for every entry and every $u\in\mathbb F_2^3$,
$$
 \left|\#\{i:X_{i,*}=u\}/n-1/8\right|\le 1/1024.                     \tag{3}
$$
Here and below $X$ refers to the translated matrix. For a uniform shift the count for any one entry and pattern is binomial with parameters $n,1/8$. By the bounded independent sum tail bound, the expected total number of violations is at most $16N\exp(-2n/1024^2)$ for list length $N=O(n)$. Choose the rows of $T$ in order, taking the first of the eight options minimizing this conditional expectation of the number of violations. For each entry and pattern add a binomial variable for the yet unassigned rows to the already fixed count. Thus the exact conditional expectation is computable by rational arithmetic with common denominator a power of eight and polynomial bit length. When the initial expectation is below one the final integer must be zero. At any size use the resulting translation even if some counts violate (3). Success is determined by (1) alone. All preparation, elimination and merging steps therefore have deterministic polynomial bit cost for every input size.

## 4. A fixed balanced triple in a random graph

Fix any $X$ satisfying (3), so its columns are independent. Sample the uniform graph matrix $A$, equivalently a uniform alternating matrix in characteristic two (symmetric with zero diagonal). Put $Y=AX$ and write $H$ for the $2n\times3$ matrix with block rows $X,Y$. We will condition on $Y$.

For any full column rank $n\times d$ matrix $U$, the possible images $AU$ are precisely the matrices $V$ for which $U^TV$ is alternating. Each allowed value has probability
$$
                       2^{-dn+d(d+1)/2}.                             \tag{4}
$$
To see this, extend $U$ to a basis matrix $B$. Congruence $A\mapsto B^TAB$ permutes the alternating matrices. Prescribing $AU$ fixes the first $d$ columns in this basis after multiplication by $B^T$. The only restrictions are those on the leading $d$ by $d$ block, leaving $d(n-d)+d(d-1)/2$ free bits in the prescribed columns before they are fixed.

For $d=3$, $Y$ therefore has the law of independent uniform bits conditioned on six independent scalar constraints. In the unconditioned model, for each given row pattern $u$ of $X$, the count of any fixed pattern $v$ of $Y$ on these rows is binomial with parameters $\#u,1/8$. Its deviation from its mean exceeds $n/8192$ with probability $\exp(-\Omega(n))$. Conditioning costs a factor at most 64. Combining (3) with a union bound, except with probability $\exp(-\Omega(n))$ all 64 joint row patterns have frequencies within $1/4096$ of $1/64$.

Fix such a $Y$. At each site let $f_i:\mathbb F_2^3\to\mathbb F_2^2$ be the linear map given by rows $i$ of $X,Y$. Every linear map occurs. For any nonzero direction $a$ and any distinct nonzero $a,b$ we have
$$
 N_a=\#\{i:f_i(a)\ne0\}\le 49n/64,\qquad
 N_{ab}=\#\{i:f_i(a)=f_i(b)\ne0\}\le13n/64 .                       \tag{5}
$$
Indeed under a uniform map the two frequencies are $3/4,3/16$, since the two directions are independent. The total absolute frequency error is at most $1/64$.

## 5. Obstructions by physical Pauli representatives

Write $\pi_A(s,t)=As+t$ on binary vector pairs. Its kernel is the graph subspace $\mathcal L=\{(x,Ax)\}$, which contains $H_0=\operatorname{im}H$. For every $a\in{\cal D}$ let $R_a$ consist of physical labels $r=(s,t)$ with $(s_i,t_i)\in\langle f_i(a)\rangle$ at every site. Then
$$
 V_{Xa}^{\perp}=\pi_A(R_a).
$$
Indeed the syndrome of the single-site generator with pair $f_i(a)$ is the transpose of row $i$ of the constraint matrix of Section 2, by symmetry of $A$. Thus failure of (1) requires a nonzero common syndrome $w$ represented by some $r_a\in R_a$ for each of the five directions. All pairwise differences of these representatives belong to $\mathcal L$.

Work modulo $H_0$ and let $h$ be the affine dimension of the five resulting points. It is at most four. The following argument separates a deterministic zero-dimensional obstruction from the cases requiring a probability bound.

### Dimension zero is impossible

Suppose $r_a=r+Hd_a$ for all $a$. For any distinct $a,b$, all maps $f$ killing both $a,b$ must also kill $d_a+d_b$, since each such map occurs at a site and there both representatives are zero. Thus $d_a+d_b\in\langle a,b\rangle$. The five affine lines $d_a+\langle a\rangle$ intersect pairwise. They are concurrent. Indeed if a third line misses the meeting point of the first two, the three lines form a triangle in an affine plane. Any line meeting all three would then have to be contained in that plane, since a single point cannot meet the three. This would put every direction in a two-dimensional space, contrary to the choice of $\mathcal D$.

For a common point $d$ we now have $r+Hd\in R_a$ for every $a$ because $Ha\in R_a$. But at every site the three lines spanned by the images of $e_1,e_2,e_1+e_2$ have zero intersection. Otherwise their three generating vectors would all equal the same nonzero binary pair, contradicting additivity. Hence $r+Hd=0$, giving $w=0$.

### Affine dimension one through four

Choose $h+1$ of the representatives forming an affine basis modulo $H_0$. For each fixed candidate basis with this independence, the conditional probability that its $h$ differences from the first point all lie in $\mathcal L$ is at most
$$
                       2^{-hn+3h+h(h+1)/2}.                         \tag{6}
$$
Indeed write the differences as $(s_j,t_j)$. If their $s_j$ are dependent modulo $\operatorname{im}X$, membership is impossible. A nontrivial combination with first component $Xu$ would have to equal $Hu$ by the graph property, contradicting independence modulo $H_0$. Otherwise apply (4) to the columns $X,s_1,\dots,s_h$ with prescribed images $Y,t_1,\dots,t_h$, dividing by the probability of $AX=Y$. Inconsistent specifications have probability zero.

It remains to count candidate bases *before* exposing the remaining randomness in $A$.

* For $h=4$ there are at most $2^{5(49/64)n}$ possibilities since each $R_a$ has $2^{N_a}$ elements. The exponent coefficient $245/64$ is below four.
* For $1\le h\le3$, at least one other representative $r_b$ lies in the affine span modulo $H_0$. Therefore
$$
                   r_b=Hd+\sum_{a\in J}r_a                         \tag{7}
$$
for a nonempty odd subset $J$ of the basis indices. The choices of indices, $J$ and $d\in\mathbb F_2^3$ cost an absolute constant. Fix any $a_0\in J$ and all basis representatives except $r_{a_0}$. Membership of $r_b$ in $R_b$ now restricts $r_{a_0}$ to the intersection of $R_{a_0}$ with a translate of $R_b$. This intersection is empty or has exactly $2^{N_{a_0b}}$ elements, since its difference space is $R_{a_0}\cap R_b$. Thus there are at most a constant times $2^{(49h+13)n/64}$ candidate bases. The exponent coefficient is less than $h$ even at $h=1$, since $15h-13\ge2$.

A union bound using (6) gives conditional failure probability $O(2^{-n/32})$. This counts candidate bases of the indicated dimension only, and uses no independence between their events. Restoring the exceptional $Y$ and then taking a union bound over $O(n)$ deterministic list entries proves exponential decay of the total failure probability. No independence of the entries is required.

## 6. Scope

The rank test is sufficient. It can fail for a given triple, including a triple with balanced rows. For example, on a star take all three seed bits zero at the center and give the leaves rows realizing every three-bit pattern. For every direction some leaf has a nonzero first bit in $g(Xa)$ and zero second bit. The syndrome generator of that local pair is the center unit vector, common to every $\pi_A(R_a)$. At sizes divisible by eight the rows can be exactly balanced. This is a limitation of the individual rank test. It does not imply a negative answer to PC-90150. Stars themselves are covered by [#2044](https://github.com/OpenRSI-Foundation/physics-commons/issues/2044).
