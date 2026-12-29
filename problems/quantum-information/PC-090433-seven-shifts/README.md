# A length bound from seven binary shifts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Consider [PC-90433](https://github.com/OpenRSI-Foundation/physics-commons/issues/3548). For all stabilizer codes satisfying its transversal T condition with $\min(k,d)$ sufficiently large, the [weighted spectral bound](weighted.md) gives
$$
                 n>7k+9.424\min(k,d).
$$
In particular a common asymptotic lower bound on rate and relative distance cannot exceed $125/2053$. For unbalanced parameters one may instead use the following complementary tradeoff, proved below for asymptotically good families,
$$
                  7k+8d+\min(k/2,4d/5)\le n+O(\log d).
$$
For a finite-length estimate put
$$
     G(s,d)=\sum_{i=0}^{s-1}\lceil d/2^i\rceil,\qquad
     H(k,d)=\max_{0\le s\le k}\{G(s,d)-2s\}.
$$
For $k\ge1$ and $d\ge3$ every such stabilizer code satisfies
$$
                    n\ge 5k+2G(k,d)+2H(k,d).                        \tag{1}
$$
One can also replace each occurrence of $G(s,d)$ in (1), including those inside $H$, by the minimum length of a binary linear code of dimension $s$ and minimum distance at least $d$. This gives the displayed tradeoff with the explicit minimum term. Keeping track of pairs of coordinates also gives the weighted obstruction.
This estimate does not require an LDPC presentation or a Clifford encoding. It applies to integer powers of physical T, and its proof only uses binary products. The idea of shifting by powers of a generic diagonal matrix comes from [Zhang and Liu, Appendix B](https://arxiv.org/pdf/2612.29978#page=15). They give an exact minimum length at distance two under more general physical rotations and additional bounds at larger distance. The estimate here uses the distance in several of the shifts. At small distances the existing bounds can be stronger. A [second argument](schur.md) gives two necessary ranks of pure-Z checks and a CSS code with an enlarged space of X checks.

## Binary data and puncturing

Write $A$ for the space of stabilizer flips, $S$ for pure-Z stabilizer supports, $C=S^\perp$, and $m=\dim A$. Then $A\subset C$ and $\dim C=m+k$ by rank-nullity on the stabilizer. Write $B$ for the matrix of physical T exponents modulo two, one row $b_i$ per logical address. Taking the fourth powers of the address gates gives pure-Z Paulis acting as the logical Z operators up to scalar. They commute with the stabilizer since they preserve its joint eigenspace. Their classes modulo $S$ are independent, since any nonempty product acts nonscalarly. Thus $B$ maps $C$ onto $\mathbf F_2^k$ with kernel $A$. A word of $A^\perp\setminus S$ has weight at least $d$.

We use the binary identity
$$
                    b_i\cdot (a u v)=0
                \quad (a\in A,\ u,v\in C),                          \tag{2}
$$
where juxtaposition is the coordinatewise product. Indeed, the diagonal of the stabilizer projector shows that strings with a nonzero projection onto the code form an affine coset of $C$. A stabilizer with flip $a$ relates amplitudes on a string and its translate by $a$. The diagonal gate preserves this relation and therefore gives equal phases there. For its integer exponents $f_j$ this gives
$\sum_j f_j a_j(1-2x_j)=0\pmod8$
for each string $x$ in the coset. Take the second mixed binary difference in $u,v$. The first difference multiplies the sign $(-1)^{x_j}$ by $-2u_j$ and the second by $-2v_j$. The result is $4\sum_j f_j a_j(-1)^{x_j} u_j v_j=0\pmod 8$, giving (2).

Take columns $c$ of a binary basis matrix of $A$, deleting zero columns and retaining one representative of each distinct nonzero column. A deleted zero column also vanishes on $C$, and two equal columns coincide on $C$, by applying distance to one or two sites. Thus the restricted $A,C$ have unchanged dimensions. Sum the removed copies of each address bit into its representative. Formula (2) and the map $B$ on $C$ are unchanged. A word on the remaining coordinates in $A^\perp\setminus C^\perp$ lifts by zero extension with unchanged weight. Use $A,B,C$ for these new data on $N\le n$ columns, and set $S=C^\perp$ there.

Here is an elementary distance estimate. Every $s$-dimensional subspace of $A^\perp$ independent modulo $C^\perp$ has support at least $G(s,d)$. This is the binary Griesmer bound. For a direct proof, project away the support of a minimum word of weight $d'\ge d$. The kernel has dimension one, and for any independent word the sum of its weight and its weight after adding the minimum word is at least $2d'$. Thus the projected minimum distance is at least $\lceil d'/2\rceil$, and induction applies. In particular
$$
                          m+k\ge G(k,d).                            \tag{3}
$$
Indeed take an information set of $C$ of size $m+k$. The words supported there and orthogonal to $A$ form a $k$-dimensional space independent modulo $C^\perp$.

## Seven shifts

Extend scalars to $K=\mathbf F_2(z_1,\ldots,z_m)$. Let $D$ be diagonal with entries $\ell_c=z\cdot c$. It is invertible and every positive power $D^{2^j}$ has its diagonal in the extended space $A$ by Frobenius. The integers $1,\ldots,6$ have at most two ones in binary. Consequently
$$
                           BD^q C=0\quad(1\le q\le6)
$$
by (2), using $a^2=a$ for binary words to obtain the one-factor identity. Here $C$ denotes a space of column vectors. For $0\le s\le6$ write
$V_s=\sum_{t=s}^6 D^t C$ and $V_7=0$.
The test $BD^{-s}$ vanishes on $V_{s+1}$ and has rank $k$ on $D^s C$ with kernel $D^s A$. Thus
$$
           \dim V_s/V_{s+1}=k+\dim (D^s A+V_{s+1})/V_{s+1}.
$$
The second term is $m$ at $s=6$. For $s=3,4$ test further by the rows
$$
                   (b_i a)^\top D^{-s-1},\qquad a\in A,
$$
viewing the product as a column before transposing. On $D^t C$ for $s<t\le6$ these tests vanish since $t-s-1\in\{0,1,2\}$ and (2) applies. At $s=5$ we can use the larger test space of rows $x^\top D^{-6}$ for all $x\in S$, since they need only vanish on $D^6 C$.

For a binary space $M$ let $r(M)$ be the rank over $K$ of the matrix with rows
$$
                 \sum_c x(c)\frac{c^\top}{\ell_c}\qquad (x\in M).
$$
These are exactly the tests $x^\top D^{-s-1}$ restricted to $D^s A$ and written in its shifted basis. Write $BA$ for the span of the binary products $b_i a$. Thus
$$
                    n\ge N\ge7k+m+r(S)+2r(BA).                     \tag{4}
$$

## Rank by successive quotients of the columns

For $U\subseteq\mathbf F_2^m$ a subspace, call $Z(U)=\{c:c\in U\}$ the zero fiber among the retained sites. Take the rows $x\in M$ that vanish throughout $Z(U)$, and sum each such row over the fibers of the quotient $c\mapsto c+U$. This gives a binary space on the nonzero quotient columns. Form the same rational matrix there using independent variables for a basis of the quotient.

Start with $U=0$. Choose a nonzero quotient column on whose fiber some allowed row has odd sum, and adjoin one lift of that column to $U$. Repeat while possible. If the process ends after $t$ steps, then $\dim U=t$ and $r(M)\ge t$.

Indeed, in the current quotient choose a basis making the chosen column $e_1$, with the corresponding invertible change of coordinates and variables. In column one the chosen row has a simple pole at $z_1=0$. In columns two and above all denominators remaining after removing the zero numerators have nonzero specialization there. Rows allowed at the next step have zero pivot sum because they vanish on the entire new zero fiber. Their entries in column one are regular as well. Restrict these rows to columns two and above and specialize at $z_1=0$. The result is exactly the next quotient matrix, allowing duplicate rows. Extend a nonsingular minor of that specialized matrix by the chosen row and first column before specialization. The determinant has nonzero coefficient of $1/z_1$, proving a rank increase by at least one. Induction proves the claim.

## Two terminal estimates

First take $M=BA$. For a nonzero terminal fiber $I$, choose a linear form on the quotient taking value one on its column. Viewed on the original columns it gives $a\in A$ equal to one on $I$ and zero on $Z(U)$. Since $b_i a$ is an allowed row, the address $b_i$ has even sum on $I$.

Each address therefore splits into single sites in the zero fiber and pairs of sites in common nonzero fibers. Every piece has syndrome in $U$. Correct it by adding a subset of the chosen pivot sites to make its syndrome zero. The corrections sum to zero for each address because the address already has zero syndrome and the pivot columns are independent. The resulting vectors of $A^\perp$ therefore span all addresses, and at least $k$ are independent modulo $C^\perp$. For each $s\le k$ select $s$ independent ones. All together they occupy at most $t+2s$ positions. The distance estimate gives $t+2s\ge G(s,d)$. This proves $r(BA)\ge H(k,d)$.

Next run the same procedure separately with $M=S$. At termination the indicator of each nonzero fiber $I$ annihilates every $x\in S$ vanishing on $Z(U)$. By binary orthogonal duality some $u\in C$ agrees with that indicator off $Z(U)$. Choose $a\in A$ as in the previous paragraph. Then $a u$ is exactly the indicator of $I$, so $b_i$ restricted to $I$ with zeros elsewhere belongs to $S$ by (2). Consequently all addresses can be supported on $Z(U)$ modulo $S$. The restriction of $A$ there has dimension $t$, since its columns span $U$. The restriction of $C$ has dimension $t+k$, since all $k$ address functionals still act independently on the restricted quotient. Repeating the information set argument for (3) gives $r(S)\ge t\ge G(k,d)-k$.

Together (3)–(4) imply (1). The only uses of $G$ are lower bounds on lengths of binary linear codes with the specified parameters, proving the replacement claim.

## An elementary asymptotic improvement

For a good family take $s=\lceil\log_2 d\rceil\le k$ to see $H(k,d)\ge 2d-O(\log d)$. For each of $m$ and $r(S)$ we have in addition a binary linear code of dimension $k$, minimum distance at least $d$ and length at most $k$ plus that quantity. We apply a binary Elias bound, giving details for the constants.

Let $N_0$ denote the length of such a classical code. By the Griesmer argument $N_0\ge k+2d-O(\log d)$, so $N_0\ge 2(d-1)$ for sufficiently large block lengths. Put
$$
   L=\min(N_0,4(d-1)),\qquad
   x=1-2(d-1)/L,\qquad
   p=(1-\sqrt{x})/2 .
$$
Shorten the code by fixing $N_0-L$ positions to zero and deleting them. At least $2^{k-N_0+L}$ words remain. A Hamming ball of radius $\lfloor pL\rfloor$ contains at most $d$ such words. Indeed for $M>0$ words in a ball let $q_j$ be the fraction differing from the center at site $j$. Two independent uniformly chosen words among them have expected distance
$$
       d(1-1/M)\le \sum_j 2q_j(1-q_j)\le 2Lp(1-p)=d-1,
$$
using concavity and $\sum_j q_j\le Lp$. Averaging the ball occupancy over centers gives
$$
               k-N_0+L\le L(1-h_2(p))+O(\log d),
$$
where $h_2$ is binary entropy. For the volume lower bound take just the coefficient at $j=\lfloor pL\rfloor$, at least $2^{Lh_2(j/L)}/(L+1)$ since $j$ is a mode for the binomial law of parameter $j/L$. Rounding costs $O(1)$ in the exponent as $p$ stays bounded away from zero and one.

For $0\le x\le1/2$ the elementary entropy series gives
$$
  1-h_2((1-\sqrt{x})/2)
     =\frac{1}{\ln 2}\sum_{j\ge1}\frac{x^j}{2j(2j-1)}
     \le \frac45 x.
$$
For instance after factoring out $x$, the first four summands and the geometric tail with denominator $90$ are bounded by
$1/2+1/24+1/120+1/448+1/720<(4/5)\ln 2$.
The last inequality follows already from $\ln 2\ge2(1/3+1/81+1/1215)$.

When $L=N_0$, this gives $N_0\ge 2(d-1)+5k/4-O(\log d)$. When $L=4(d-1)$ it gives $N_0\ge k+12(d-1)/5-O(\log d)$. In both cases
$$
                 N_0-k\ge 2d+\min(k/4,2d/5)-O(\log d).
$$
Using this twice in (4) proves the claimed tradeoff.

## Higher phase levels

Fix $h\ge3$. Suppose each logical address applies $\operatorname{diag}(1,e^{2\pi i/2^h})$ using physical integer powers of that gate. With $L=2^h-1$, the same proof gives
$$
        n\ge Lk+2(G(k,d)-k)+(2^{h-1}-2)H(k,d).
$$
Indeed the $2^{h-1}$-th powers give the same logical Z operators. Taking $h-1$ differences in the stabilizer phase identity gives the analogue of (2) with one flip and $h-1$ words of $C$. Repeating binary factors gives all shorter identities. Use $s=0,\ldots,L-1$. Each nonzero difference between shift indices has binary weight at most $h-1$, so every stage contributes $k$. The last two stages give the same two additional terms $m$ and $r(S)$. Among the final $2^{h-1}$ stages all the others admit the $BA$ test since $0\le t-s-1\le 2^{h-1}-2$ has binary weight at most $h-2$. This proves the estimate and, for good families, $(2^h-1)k+2^h d+\min(k/2,4d/5)\le n+O_h(\log d)$.

## Scope and checks

The proof permits any pivot sequence and does not assume independence of the original physical columns. It uses the distinct columns only after merging equal ones. It does not decide the existence of good families. The [finite checks](check_ranks.py) compare the rank estimates on explicit examples. The [output](ranks.txt) and [verification record](trace/README.md) specify their scope. The [weighted proof](weighted.md) includes a separate [exact certificate](check_weighted.py) and its [output](weighted.txt). See the [work log](log.md) for sources and reproducibility.

OpenAI Codex assisted with research, proof development and verification.
