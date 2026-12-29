# How many eigenvalues are necessary?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Under the assumptions of [phases.md](phases.md), there is a stronger conclusion for the full logical space. If two eigenvalues have ratio of order at least four, there are at least four distinct eigenvalues. If the ratio has order at least eight, there are at least eight distinct eigenvalues. The second assertion uses the optional arithmetic improvement in Section 5 below for $257\le M<1025$. In fact the corresponding phase residues all occur already on one field line.

We use only the uniform dyadic denominator and the vanishing of excluded Fourier coefficients from [Sections 1–2 of the spectral proof](phases.md). Write $H$ for the **precision** in that denominator. Use $h\le H$ for the **target exponent** in the desired count $2^h$, and put $L=2^h-1$. Here $E$ has order $2^a$, $Q=2^a-1$ and $m_i=2\nu(M+2i)$ divides $a$ for each axis $1\le i\le8$. Use the excluded characters defined in [the local relation theorem](polynomial.md). In particular every nonexcluded character admits a representation as a sum of at most four powers of two, whose indices on at least one axis have pairwise cyclic distances at most $\nu$ modulo $m_i$. Character zero is excluded because $a>4$ and merging equal powers cyclically cannot turn a nonempty list of at most four powers into the all-ones representation of zero.

## 1. A sufficient bound

Assume $h\ge2$, $4L<a$ and put
$$
     K_h=\max_{1\le d\le4}
         \frac{(L-1)(d(d-1)+1)\big(2\nu+1+2(4-d)L\big)}{2\nu}.
$$
Either of the following bounds suffices for the count $2^h$ whenever there is an eigenvalue ratio of order at least $2^h$.

* A direct union bound suffices if $8 K_h<M+2$.
* Section 5 improves this to $2\lfloor K_h\rfloor<M+2$.

For $\nu\ge4$ the maximum possible values of $K_2$ and $K_3$ are respectively $234/8$ and $966/8$, by testing the four values of $d$ at $\nu=4$. For $h=2$ the direct bound holds at $M\ge257$. For $h=3$ it holds at $M\ge1025$. The improved bound holds at $M\ge57$ and $M\ge239$, respectively, whenever the other input assumptions apply. All these parameter choices satisfy $4L<a$. For the smaller choices the inputs used here are the local relation theorem and the first two sections of [phases.md](phases.md), which do not need the subsequent shift estimate there.

## 2. Reduction to a single line and separated shifts

Normalize the phase at zero to one and write it as $\exp(2\pi i f/2^H)$ with $f(0)=0$. All ratios have power-of-two order. Let $2^b$ be the largest order of an eigenvalue after this normalization. It is also the largest order of a ratio since the values lie in a cyclic group of order a power of two and include one. Thus $b\ge h$. Every value of $f$ is divisible by $2^{H-b}$, and some $f(v)$ has quotient odd. On $E^\times$ use
$$
                        g(\lambda)= f(\lambda v)/2^{H-b}\pmod{2^h}.
$$
The quotient is defined first modulo $2^b$, then reduced. All excluded scalar Fourier coefficients of $g$ vanish in $\mathcal O_h$ by the coefficient vanishing for $f$ modulo $2^H$ and compatibility of multiplicative lifts with reduction. Write $A_e$ for these Fourier coefficients of $g$, including those at nonexcluded characters, so
$$
                    g(\lambda)=\sum_{e\bmod Q} A_e[\lambda]^e.
$$
As $g(1)$ is odd there is a unit coefficient. The reduction of $g$ modulo two takes binary values, so $\overline A_{2e}=\overline A_e^2$. All binary rotations of an exponent with unit coefficient therefore have unit coefficients.

Choose a unit coefficient whose exponent has the largest binary digit count $d$ among units. Use representatives $1,\ldots,Q-1$ for nonzero exponents. We have $1\le d\le4$, since every nonexcluded exponent is represented by at most four powers and merging equal powers can only lower the digit count. Denote the set of occupied digit positions by $S\subset\mathbf Z/a$. We want $L$ translates
$$
                       S_j=S+J_j\qquad(1\le j\le L)
$$
such that positions from different translates have cyclic distance at least
$$
                         B=\nu+1+(4-d)L
$$
modulo **every** $m_i$. In particular these translates are disjoint. For a new shift $J$ the forbidden intervals on each axis have radius $B-1$, centered at $J_j+x-y$ for previous shifts and $x,y\in S$. The number of distinct differences $x-y$ is at most $d(d-1)+1$. The failure probability of a uniform $J\bmod a$ is therefore bounded by
$$
       (L-1)(d(d-1)+1)(2B-1)\sum_i\frac1{m_i}
                    \ \le\ \frac{8K_h}{M+2}.
$$
Under the first bound of Section 1 this proves existence by successive choices. The second bound is justified separately in Section 5.

## 3. The frequency contributed by all the translates

Let $e_j$ be the exponent with digit set $S_j$. The character
$$
                              e_*=\sum_{j=1}^L e_j\bmod Q
$$
has exactly $dL<a$ digits, the disjoint union of the $S_j$. We establish three facts about representations of $e_*$ as a sum of at most $L$ nonexcluded frequencies.

1. The number of summands must be exactly $L$.
2. All summands must be distinct.
3. If their Fourier coefficients are all units, the only unordered list is $\{e_1,\ldots,e_L\}$.

For each summand take its representation by at most four powers as specified at the start of the note, choosing the same representation for repeated summands. Merge equal powers by carrying to the next digit, with the indices taken cyclically. Each operation reduces the number of powers by one. The final distinct digits are those of $e_*$, by uniqueness of a nonzero residue represented by distinct powers. The total number of carries is at most $4L-dL$. Every initial power has a final descendant digit, at most $(4-d)L$ steps forward. For any two initial powers in the same summand, their forward displacements differ by at most $(4-d)L$. Thus on the axis witnessing the summand's representation, their descendant digits have cyclic distance at most $\nu+(4-d)L$. They must belong to the same translate. This also holds across two identical summands since their initial representations were chosen identically.

Every translate has a descendant digit, so covering $L$ translates needs at least $L$ distinct summands. Finally, if all coefficients are units, each summand has at most $d$ ordinary binary digits. Adding those ordinary representations must give $dL$ digits, so they each have exactly $d$ and there is no carry. For each summand the ordinary digits come from its own initial powers, by performing the merges within summands first. Hence they lie in one translate and exhaust it. This proves all three facts.

## 4. Detecting every residue by a falling factorial

Fix a desired value $u\in\{0,\ldots,2^h-1\}$. Take the integer $c\in\{0,\ldots,2^h-1\}$ with $u+c\equiv L\bmod 2^h$. Write
$$
                P_L(X)=X(X-1)\cdots(X-L+1),\qquad w=v_2(L!).
$$
Use the ring $\mathcal O_N$ of [Section 5 of the local relation theorem](polynomial.md) for $N\ge\max(h,w+1)$. Lift each nonzero $A_e$ arbitrarily to $\widetilde A_e$ in that ring and keep every zero coefficient exactly zero. Put $G(\lambda)=\sum_e\widetilde A_e[\lambda]^e$. Only its reduction modulo $2^h$ is prescribed.

For any nonnegative integer $x$ and any $y\in2^h\mathcal O_N$ we have
$$
                         P_L(x+y)\equiv P_L(x)\pmod{2^{w+1}}.          \tag{6}
$$
Indeed use the polynomial identity
$$
                    P_L(x+y)=\sum_{j=0}^L\binom Lj P_{L-j}(x)P_j(y),
$$
with $P_0=1$, obtained for nonnegative integers by counting ordered selections and hence valid identically. For $j>0$ the factor $P_j(y)$ is divisible by $2^{h+v_2((j-1)!)}$ since $j\le L<2^h$. Also $P_{L-j}(x)$ is divisible by $(L-j)!$. Including the binomial coefficient gives divisibility by $2^{w+h-v_2(j)}$, which implies (6).

If $g$ never attained $u$, the function $P_L(G+c)$ would vanish modulo $2^{w+1}$ everywhere. In fact by (6) its value is congruent to $L!\binom{x}{L}$ with $x$ the nonnegative integer representative of $g$ plus $c$. The binomial coefficient is odd exactly when all its low $h$ digits in $x$ are one. This follows by expanding $(1+T)^x$ over the binary field using the binary digits of $x$. Equivalently it is odd exactly when $g=u$.

On the other hand the Fourier coefficient of $P_L(G+c)$ at $e_*$ gets no contribution from powers below $L$ by Section 3. Its leading term $G^L$ contributes
$$
                    L!\!\!\sum_{\{v_1,\ldots,v_L\}:\ \sum v_j=e_*}
                            \widetilde A_{v_1}\cdots\widetilde A_{v_L},
$$
where only distinct nonexcluded frequencies with nonzero coefficients need be included. Every unordered set contributes exactly $L!$ permutations. Exactly one product is a unit by Section 3. The sum is therefore a unit and its multiple by $L!$ is nonzero modulo $2^{w+1}$. This contradicts the supposed vanishing. We conclude that $g$ attains every residue on $E^\times$. Distinct residues give distinct original eigenvalues, proving the result.

## 5. Optional arithmetic improvement for the eight axes

We prove the second bound in Section 1. Set $D=M+2$ and $d_i=M+2i$, so $m_i=2\nu d_i$. In one step of the greedy choice in Section 2 form the list of forbidden **integers** obtained by taking all intervals of radius $B-1$ about $J_j+x-y$ with the previous shifts and the distinct differences modulo $a$. Use any integer representatives. The same list reduces to the relevant forbidden residues modulo each $m_i$, because all $m_i$ divide $a$. Its length is at most $2\nu K_h$.

Choose $z\bmod 2\nu$ occurring at most $\lfloor K_h\rfloor$ times on this list, and seek $J=z+2\nu y$. Subtract $z$ from those occurrences and divide by $2\nu$, obtaining one list $F$ of forbidden integers for $y$ to avoid modulo all $d_i$. Its length $n$ satisfies $n<D/2$. Repetitions are allowed.

Let $g_i=\gcd(105,d_i)$, where $105=3\cdot5\cdot7$. For distinct $i,j$ the odd integer $\gcd(d_i,d_j)$ divides $|i-j|\le7$ and so divides $105$. We will choose $Y\bmod 105$ such that for each $g_i$,
$$
                \#\{x\in F:x\equiv Y\bmod g_i\}<D/g_i.             \tag{7}
$$
Given this choice, among the $d_i/g_i$ residues modulo $d_i$ extending $Y\bmod g_i$ there is one unused by $F$. Pick any such residue on every axis. The choices agree modulo all pairwise greatest common divisors and hence extend to a single integer $y$ by the Chinese remainder theorem. This gives the required shift.

To see (7), regard $Y$ as three coordinates modulo $3,5,7$. A residue modulo a divisor $g$ of $105$ is called bad if at least $D/g$ list elements have that residue. The fraction of bad residues modulo any such $g$ is at most $n/D<1/2$. Modulus one is automatically harmless.

Suppose first that no $g_i$ is $105$. The two-prime divisors $g_i$ that occur form a star on the three primes, allowing an empty star. Indeed a triangle would require occurrences of all of $15,21,35$. If a $d_i$ is divisible by $35$, another $d_j$ divisible by $15$ must be ten away and one divisible by $21$ must be fourteen away, since the eight odd numbers have total span fourteen. They must lie on the same side, but then differ by four and cannot both be divisible by three. A single number realizing two of these divisibilities would be a multiple of $105$.

Choose a center prime $p$ of the star, arbitrarily if empty. Take its least occupied residue, containing at most $n/p$ list entries. It is good for $p$. For either remaining prime $q$, fewer than half its residues are bad for the single modulus $q$. Also fewer than half make the joint residue bad modulo $pq$ with the fixed center, since all those counts sum to at most $n/p<D/(2p)$. Thus each remaining coordinate can be chosen independently avoiding both restrictions. This proves (7) in this case.

Finally, if a $d_i$ is divisible by $105$, none of the other seven can be divisible by a product of two of these primes. The smallest possible nonzero even difference between two multiples of that product is at least thirty. Only the single-prime and full-modulus restrictions remain. Let $p$ now denote the largest of the three fractions of bad single-prime residues. We have $p<1/2$. If every triple of good single-prime residues were bad modulo $105$, its product set would account for at least $D(1-p)^3$ list entries. The bad single-prime residues of the coordinate attaining $p$ would already account for $Dp$ other entries. But
$$
                p+(1-p)^3\ \ge\ p+\tfrac12(1-p)^2
                   =\tfrac12(1+p^2)\ \ge\ \tfrac12,
$$
contrary to $n<D/2$. A good triple exists. This proves (7) and completes the improved shift argument.

OpenAI Codex assisted with research, proof development and verification.
