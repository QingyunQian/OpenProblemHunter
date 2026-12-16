# Arbitrary Hadamard doublings admit an antipodal spectrum

## 1. Statement and spectral criterion

A complex Hadamard of order $n$ has unit-modulus entries and orthogonal rows of squared norm $n$. A monomial unitary is a product of a permutation matrix and a diagonal unitary.

**Theorem.** For any two complex Hadamards $A,B$ of order four, at least 2048 distinct row permutations admit row phases giving an antipodal spectrum, counting multiplicities, for

$$
U=\frac{1}{\sqrt8}\begin{pmatrix}A&B\\ A&-B\end{pmatrix}.
$$

The result also holds for $U^T$ and all two-sided monomial equivalents of either matrix. Indeed, for each successful multiplier $M$, transposition followed by moving the right factor to the left by similarity gives the multiplier $M^T$ for $U^T$. For $Q_1 U Q_2$ take $Q_2^* M Q_1^*$. This partial result addresses [PC-90129](https://github.com/OpenRSI-Foundation/physics-commons/issues/1725).

For an eight-dimensional unitary $W$, write $e_j(W)$ for the sum of its principal minors of order $j$. The relations $e_{8-j}(W)=\det(W)\overline{e_j(W)}$ follow from the unit-modulus eigenvalues. Consequently $e_1=e_3=0$ makes the characteristic polynomial even, which gives the required spectral pairing.

Use the indices $0,\ldots,7$. For a complex Hadamard $G$ of order eight, set $V_{ij}=G_{ij}/G_{ii}$ and $b_T=\det V_{T,T}$ for each triple $T$. For $z\in(S^1)^8$, the unitary $W=\operatorname{diag}(z)V/\sqrt8$ has $e_1=0$ exactly on

$$
X=\{z:\sum_i z_i=0\}.
$$

There $e_3=0$ is equivalent to $F(z)=0$, where

$$
F(z)=\sum_{|T|=3} b_T\prod_{i\in T} z_i.
$$

## 2. Winding numbers without a smoothness assumption on $X$

Suppose $F$ never vanishes on $X$. Its winding on a closed loop is an integer, constant under homotopy and additive under concatenation. When disjoint groups of phases each sum to zero, they can be rotated independently. The loop rotating all the groups at once has winding equal to the sum of the individual windings, since the diagonal loop in the parameter torus is homotopic to the concatenated coordinate loops. This simultaneous winding is three by homogeneity.

**Paired shapes.** On any even number of labeled indices, configurations formed by opposite pairs are path connected. For fixed pairing they form a torus. A switch from $(i,j),(k,l)$ to $(i,k),(j,l)$ is possible at $z_i=z_l=1$, $z_j=z_k=-1$. Such switches connect all perfect matchings by fixing one target pair at a time.

Let $w_{ij}$ be the winding when a single opposite pair $i,j$ rotates once, with the other six indices in opposite pairs. It is independent of all starting values and of the complement pairing by the preceding connectivity. For four distinct indices $i,j,k,l$, rotating the four together is independent of their pairing, so

$$
w_{ij}+w_{kl}=w_{ik}+w_{jl}=w_{il}+w_{jk}.
$$

It follows that $w_{ij}=d_i+d_j$ with all $d_i$ in $\frac12\mathbb Z$. Indeed put $2d_i=w_{ij}+w_{ik}-w_{jk}$ with distinct auxiliaries $j,k$. Switching one auxiliary preserves the expression, and all auxiliary pairs are connected by such changes. Adding formulas for $i$ and $j$ with common third index gives the identity. All $d_i$ are integral or all have fractional part $1/2$. Rotating four opposite pairs gives $\sum_i d_i=3$.

**Triangle loops rule out half-integers.** On five labeled indices, configurations consisting of an equilateral triple and one opposite pair are path connected. For a fixed labeling of the three roots $1,\omega,\omega^2$ of unity on the triple and an ordered pair $1,-1$, the two groups can rotate freely. A label in either group may be exchanged with one in the other group at a point where their phases agree. The transpositions between these two groups generate every permutation of the five slots. Hence all the labeled tori are connected by intersections.

For each triple $T$ fix one ordering of the cube roots and let $h_T$ be the winding on rotating this triangle, with the other five indices in a triangle and a pair. The preceding argument gives independence of the complement. For disjoint triples $T,R$ with remaining pair $i,j$, the three rotations yield

$$
h_T+h_R+w_{ij}=3.
$$

Here the winding of the pair is still $w_{ij}$. To see this, rotate one complementary triangle until its set of values is the negative of the other triangle's values, so the six vertices form opposite pairs throughout the pair loop at the end of this deformation.

Consequently $h_T-\sum_{i\in T}d_i$ changes sign between disjoint triples. Among indices $0,\ldots,6$ the seven triples $\{3k,3k+1,3k+2\}$ modulo seven, for $k=0,\ldots,6$, form an odd cycle with consecutive triples disjoint. The difference must vanish along the cycle. Thus at least one triple sum of $d_i$ is an integer. This excludes the all-half-integer alternative.

## 3. A test with seven quartet splits

Identify the indices with their three-bit vectors. For each nonzero binary vector $u$, let $Q=\{i:u\cdot i=0\}$ and $Q'=Q^c$. On each side independently choose a closed configuration consisting of two opposite pairs. Define

$$
P_Q=\sum_{i\in Q} c_i \prod_{j\in Q\setminus\{i\}}z_j,
\qquad c_i=b_{Q\setminus\{i\}}.
$$

Suppose for all seven splits the two sides can be chosen with $|P_Q|=|P_{Q'}|$. Rotate $Q$ by $t\in S^1$. The resulting polynomial in $t$ has degree at most three and constant and cubic coefficients $P_{Q'}$ and $P_Q$. Under the nonvanishing assumption its winding is the number of zeros in the open disk. This must be one or two. If both coefficients vanish, the polynomial is divisible by $t$ and has degree at most two. Otherwise the product of the three root moduli equals one and none is one, so some are inside and some outside.

The same winding is $r_u=\sum_{i\in Q}d_i$. Thus $\sum_i(-1)^{u\cdot i}d_i=2r_u-3=\pm1$ at each nonzero $u$. The constant coefficient is three. Orthogonality of the eight binary characters gives $8\sum_i d_i^2=9+7=16$, impossible because $d_i^2\ge d_i$ for integers and $\sum_i d_i=3$. This proves the criterion.

Two elementary tests suffice for the endpoint equality. Since $|P_Q|=|\sum_{i\in Q} c_i\bar z_i|$, a pairing $(i,j),(k,l)$ with $|c_i-c_j|=|c_k-c_l|$ permits $P_Q=0$ by choosing opposite contributions. Alternatively let

$$
E(Q)=\sum_{i<j,\ i,j\in Q}|c_i-c_j|^2.
$$

Averaging $|P_Q|^2$ over the three pairings and two independent uniform pair phases gives $E(Q)/3$. The range on paired shapes is a closed interval by compactness and path connectivity, so it contains this mean. Therefore $E(Q)=E(Q')$ also suffices.

## 4. Two families with a prescribed row order

For $|x|=|y|=|a|=|b|=|c|=1$, put

$$
H(x)=\begin{pmatrix}
1&1&1&1\\
1&-1&x&-x\\
1&1&-1&-1\\
1&-1&-x&x
\end{pmatrix},\qquad D=\operatorname{diag}(1,a,b,c).
$$

Let $P$ be either the identity or the permutation interchanging indices 1 and 2 in zero-based notation. Take $A=H(x)$ and $B=DPH(y)P$. **For these displayed orders the multiplier can always be diagonal.**

We apply §3 directly to $G=\sqrt8 U$. The table describes the identities for the six splits giving zero endpoint moduli. Two juxtaposed indices denote an opposite pair. The same entries work for both choices of $P$ except in the sixth line.

| $u$ | First quartet pairing | Complement pairing |
|---|---|---|
| 1 | 02, 46 | 13, 57 |
| 2 | 01, 45 | 23, 67 |
| 3 | 03, 47 | 12, 56 |
| 4 | 01, 23 | 45, 67 |
| 5 | 05, 27 | 14, 36 |
| 6, identity | 01, 67 | 23, 45 |
| 6, interchange | 06, 17 | 24, 35 |

In every cell with pairs $ij,kl$ the identity is $|c_i-c_j|^2=|c_k-c_l|^2$ for the local quartet in that cell. At $u=7$ we have

$$
E(\{0,3,5,6\})=E(\{1,2,4,7\}).
$$

Here is an exact finite verification of the identities. In the Laurent polynomial ring on the five symbols $x,y,a,b,c$, store each matrix entry as a sign and an exponent vector in $\mathbb Z^5$. Divide each row by its diagonal by multiplying signs and subtracting exponent vectors. Expand each of the 56 principal triple determinants by its six signed permutations. For a difference with coefficients $p_r$, use

$$
\left|\sum_r p_r X^r\right|^2=\sum_{r,s}p_r p_s X^{r-s}
$$

on the unit torus. The coefficients are integers and $X=(x,y,a,b,c)$. [verify.py](verify.py) applies these rules and compares coefficient dictionaries, discarding zero terms. The [results](verification.txt) give the displayed pairings and show that the equal energy polynomials have 35 nonzero terms in the aligned case and 67 in the crossed case. This checks all parameter values, including degeneracies. The seven splits now give a zero of $F$ by §3. The proof uses only row phases at this step.

## 5. Reduction, prescribed permutations and prior scope

We give the order-four classification needed here. Say two rows form a sign pair if their entrywise ratio is a fixed phase times two plus and two minus signs. Every order-four complex Hadamard has such a pair. In fact dephase the first row and column to ones. Every other row and column sums to zero, and four unit complex numbers summing to zero form two opposite pairs. To see the latter, a nonzero sum of two unit vectors determines them up to exchange, and if their sum is zero they already form a pair.

If a noninitial row is real, it forms a sign pair with the first row. Otherwise every noninitial row contains exactly one minus one. Each noninitial column also contains a minus one, so the three occurrences can be placed on the diagonal by permuting columns. The row and column sums then force the lower-right block to be

$$
\begin{pmatrix}-1&v&-v\\-v&-1&v\\v&-v&-1\end{pmatrix}.
$$

The scalar product of the first two full rows corresponding to this block gives $\bar v-v=0$, a contradiction.

Label a sign pair as rows 0 and 2. Make row 0 all ones by column phases and put row 2 in the form $(1,1,-1,-1)$ by reordering columns and choosing its phase. Each remaining row is now $(s,-s,t,-t)$ by orthogonality to those two. After row rephasing the two remaining ratios $t/s$ must be negatives of each other by mutual orthogonality. This is exactly $H(x)$. The remaining two rows are another sign pair. This proves the claim for either order within either pair and either choice of which pair goes first.

Choose one sign-pair partition for $A$ and one for $B$. If they agree, label rows so that both partitions are $02\mid13$. Otherwise label one row 0, its partner for $A$ as 2 and its partner for $B$ as 1. Label the remaining row 3. This is one common row permutation on the two halves, applied also to the corresponding two column blocks by similarity. Independent permutations and phases of the columns of $A$ and $B$ together with common row phases put $A$ in the form $H(x)$ and $B$ in the form $D P H(y) P$ above. Indeed any extra row phases needed to normalize $B$ remain in $D$, and one common scalar on its columns sets $D_{00}=1$. This proves the universal doubling claim.

More specifically, in the common labeling there are eight permitted column permutations for $A$. Choose which sign class of its row ratio occupies the first two slots and order each class in two ways. The same eight choices for $B$ are independent, with its slots further permuted by $P$. A right monomial $R$ and left diagonal $D_0$ giving an antipodal $D_0 U R$ yield the left multiplier $R D_0$ by similarity. Thus these choices give 64 distinct prescribed, block-preserving permutations of the desired multiplier. A common relabeling by similarity just conjugates the list of permutations.

Independently swap or leave fixed each twin row pair $i,i+4$ before the construction. Each swap multiplies a row of $B$ by minus one and leaves the chosen partition intact. Keep the same row labels and the same sets of column permutations for all these choices. The 16 resulting lists are disjoint. Indeed the permutation of the final left multiplier is a block-preserving permutation following the chosen swaps, so the input rows crossing the block boundary recover those swaps. The phase-only theorem therefore supplies $64\cdot16=1024$ prescribed permutations. Transposition inverts their permutations and two-sided monomial equivalence preserves their distinctness.

### Comparison with a symmetric-factor construction

Existence with an unrestricted permutation also follows by adapting [Ma's symmetric-factor construction](https://github.com/giugame/qmiep-unitaries/blob/fcc740455176377b66c8f41c4eb807994668d25a/paper/main.tex). In fact this gives a second, disjoint list of 1024 permutations. Here is a direct derivation, to specify the scope of the phase-only claim.

Let $J$ be the zero-based interchange of indices 1 and 2. On any of the canonical forms of §4, right multiplication by $R_2=\operatorname{diag}(J,JD)$ makes the two order-four blocks symmetric. Indeed $H(x)J$ is symmetric. The second block becomes $D H(y) J D$ or $D J H(y) D$, both symmetric. The normalized doubling after this right multiplication is $S_1 S_2$ with $S_1=H_2\otimes I_4$ for the normalized two-by-two Walsh matrix and $S_2$ block diagonal symmetric. Fix any skew monomial $K$ of order four, for instance two diagonal copies of the real two-by-two skew swap. Then $M_0=I_2\otimes K$ commutes with $S_1$. Transposition takes $M_0 S_1 S_2$ to $-S_2 S_1 M_0$, which is similar to $-M_0 S_1 S_2$. Thus the spectrum is antipodal.

To count these orders work in the same common labeling as before. If the canonical form was obtained as $L T U R$ with $L$ diagonal, $T$ twin swaps and $R$ block-preserving, the first construction has row permutation that of $RT$. The second construction gives $M_0 L T U R R_2$, hence by similarity a left multiplier $R R_2 M_0 L T$. Its permutation differs by a fixed extra factor $J\tau$ on each block, inserted between the block-preserving permutations and the twin swaps. Here $\tau$ is the double transposition of $K$.

For clarity, write the permutation of the first block of $R$ as $\rho$ such that column slot $j$ takes the original column $\rho(j)$. Each of its eight permitted values maps the partition $\gamma=01\mid23$ onto one fixed partition of original columns, determined by the sign ratio of the chosen two rows of $A$. Since $\tau$ preserves every partition into two pairs but $J$ moves $\gamma$ to $02\mid13$, none of the permutations $\rho J\tau$ occurs in the first list. This argument continues to hold when other sign pairs also exist, since one fixed pair was used. As before, distinct twin swaps can be read off from the multiplier. Thus the two constructions together guarantee **at least 2048 distinct successful row permutations** for every doubling, including transposes and monomial equivalents.

In particular for the specific displayed canonical orders in §4, the identity permutation occurs directly in the first construction. For nonreal $x$ the row sign-pair partition of $H(x)$ is uniquely $02\mid13$, while that of its columns is $01\mid23$. A right monomial making it symmetric must permute the latter into the former. This permutation cannot be canceled by the double transposition in the direct symmetric-factor construction above. The additional conclusions here concern which orders work and their guaranteed number.
