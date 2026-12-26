# Strict enhancement on a periodic 4 by 4 lattice, with integer certificates

For the row-even, row-odd, column-even, column-odd cycle on a periodic $4\times4$ qubit lattice, the gate
$$
 u=\exp i(\alpha XX+\beta YY+\gamma ZZ),\qquad
 \alpha=\pi/4,\qquad
 \{\cos^2(2\beta),\cos^2(2\gamma)\}
 =\{\text{roots of }t^2-1.35t+0.36=0\}
$$
has **strictly larger second-moment gap** than independent Haar gates. The full-cycle radii outside the global invariants satisfy
$$
 \rho_u < 1/36 < (17/100)^2 < \rho_H .
$$
The proof checks every direction in the quotient, not just a translation-invariant sector or a power-method estimate. There is an open neighborhood with strict enhancement. We also give a uniform exclusion region for direction-paired cycles on arbitrary even tori. The positive result for all sizes remains open.

## Reduction

Put $x=e_u/e_H$, $g=g_u$, $r=2d/(d^2+1)$. At each site use the normalized identity and replica swap as basis $0,1$, with Gram off-diagonal $1/d$. The independent local twirls project into their span. A bond fixes $00,11$ and acts by
$$
 10\mapsto c(00+11)+a\,10+b\,01,\quad
 01\mapsto c(00+11)+b\,10+a\,01,
$$
$$
 c=rx/2,\qquad a=1-x/2-g,\qquad b=g-x/2 .
$$
For a check, the two overlaps with the input mismatch and its reverse are $1-E(u)$ and $1-E(u\,\mathrm{SWAP})$ where $E$ is the linear entropy of the normalized operator Schmidt weights. This follows by contracting the output swaps against the two replicas. The equal configurations have overlap $1/d$ with either mismatch, forcing $c(1+d^{-2})+(a+b)/d=1/d$. The sum and difference relations
$$
 e_u=[E(u)+E(u\,\mathrm{SWAP})]/(1-d^{-2})-1,\qquad
 2g-1=[E(u)-E(u\,\mathrm{SWAP})]/(1-d^{-2})
$$
give the displayed columns. This uses the convention of [More global randomness from less random local gates](https://arxiv.org/abs/2410.24127). The local images outside the twirl range are zero. The two uniform strings are fixed and can be discarded because they cannot feed back into other strings. The quotient has the spectrum on the Haar complement apart from zero modes: the latter complement is invariant by unitarity of each circuit before averaging.

For qubit Cartan angles put $X_i=\cos^2(2\alpha_i)$. Expanding the commuting exponentials in $I,XX,YY,ZZ$ gives four Schmidt probabilities. Their three nontrivial binary Fourier coefficients are pair products of the $\cos(2\alpha_i)$ up to signs and permutations. Squaring and summing gives $E(u)=(3-\sum_{i<j}X_iX_j)/4$. Multiplying by SWAP sends $X_i$ to $1-X_i$. Thus $g=1-\sum X_i/3$ and $e_u=2(\sum X_i-\sum_{i<j}X_iX_j)/3$. Both roots are in $[0,1]$. The chosen point gives $e_u=0.66$, $g=0.55$, $x=1.1$. In particular $b=0$, $a=-1/10$, $c=11/25$. The negative entry precludes a direct Perron comparison.

## A variable-power column test

Write $R$ for both row layers, $J$ for transposition of the square, and $T=JR$ in the quotient. One full cycle is $T^2$. With positive weights $w_i$, it suffices that **for each** column $i$ there is an integer $k_i\ge1$ such that
$$
 \sum_j w_j |(T^{k_i})_{ji}| < t^{k_i} w_i .
$$
Indeed take a left eigenvector of maximum-modulus eigenvalue and choose $i$ maximizing its absolute component divided by $w_i$. Apply just the test at that index. This proves $\rho(T)<t$ even for a nonnormal signed matrix. The power can be chosen after seeing each column, saving substantial computation.

Use $B=2^{54}$. The [verifier](verify.py) constructs integer weights from twelve rounded iterations of the Haar transpose with positive integer rescaling, then takes an orbit minimum. They lie in $[1045334247152178,B]$. The iterations are a way of proposing weights only. A fresh application of the Haar transpose rounded **down** gives $100(T_H^T w)_i>17w_i$ everywhere. This is a lower bound on the true nonnegative operator by monotonicity of every local update. Iteration proves $\rho(T_H)>17/100$ with strictness from finiteness.

In binary coordinates along each axis the four permutations $j\mapsto j\ \mathrm{xor}\ a$, $a=0,1,2,3$, preserve both matchings. Together with global bit complementation they generate a group of order 32. Transposition normalizes the group, so each power of $T$ sends equivalent columns to permutations of one another. We explicitly check weight invariance. Integer roundoffs in the proposal need not respect the symmetry, which is why orbit minimization is performed. It is only the **exact** columns that are related by the symmetry. The program covers 65,534 nonuniform strings with 2,287 representatives.

Starting with $B e_i$, propagate the signed column using integer truncation toward zero. For each mismatch pair of input coefficients $b_1,b_2$ add $11(b_1+b_2)/25$ to each equal output, and replace the two mismatch entries by $-b_j/10$. There is less than one integer unit of error in each updated entry. The exact unweighted column norm of each bond is at most one, since $2c+|a|=0.98$ for a mismatch. Transposition and deletion of the uniform entries are contractions too. The total unweighted error after $k$ half steps is at most $16k\,2^{16}$ integer units. Multiplying by $B$ bounds the weighted error. With $z$ the integer output the actual test is
$$
 \sum_j w_j |z_j|+16k\,2^{16}B
 < \left\lfloor Bw_i/6^k\right\rfloor .
$$
No floating comparison or eigenvalue solver is used. The intermediate column one-norm stays below $B+128\,2^{16}$ and the dual weights never exceed $B$. Local numerators fit signed 64 bits. Weighted sums and threshold numerators fit signed 128 bits. The [output](trace/check.txt) records 2,023 successes at power four, 263 more at power five and one at power six.

For example the conclusion persists if both $|x-1.1|$ and $|g-0.55|$ are at most $10^{-10}$ at a physically attainable point. A single-bond change has induced one-norm at most $3.8\,10^{-10}$ and remains contractive. At most 96 bonds enter any certified column. Dividing by its weight magnifies the additive error by less than 18, giving below $6.6\,10^{-7}$. For $k=4,5,6$ this is smaller than $0.169^k-(1/6)^k$. The same argument now gives $\rho(T)<0.169$.

## An all-size exclusion for consecutive pairs of layers

Consider dimension $D$ and the usual cycle with the two alternating matchings of each axis consecutive, in any fixed axis order. Haar resolves a mismatch by choosing either equal string with probability $1/2$ and multiplying the trajectory weight by $r$. All paths reaching a uniform string are discarded. After the first layer the Hamming weight is even. Hence every subsequent occupied matching (one with a mismatch) has at least two mismatches.

An empty two-layer axis block means that the string is constant along each line in that direction. After $m$ consecutive empty blocks in distinct directions the string is replicated at least $4^m$ times along those axes. At the next nonempty block the first occupied matching therefore has at least $4^m$ mismatches, since prior empty matchings did nothing. For $m\ge1$, $4^m\ge 2(m+1)$, paying for all preceding empty blocks as well. No $D$ consecutive empty blocks can occur on a surviving path. Thus over $p$ cycles every survivor pays at least $2Dp-O(D)$ mismatches, allowing for the endpoints. Taking the maximal surviving weighted column sum and then the $p$th root gives
$$
 \rho_H\le r^{2D}.
$$

If $a,b\ge0$, the one-defect strings alone give a nonnegative principal subdynamics. Each layer keeps total one-defect weight $a+b=1-x$ by staying or moving to the matched neighbor. Other branches cannot cancel it. Thus $\rho_u\ge(1-x)^{2D}$. In particular
$$
 \boxed{\quad x/2\le g\le1-x/2,\qquad x\le1-2d/(d^2+1)
 \quad\Longrightarrow\quad \text{no strict enhancement}.\quad}
$$
The replication argument assumes consecutive axis pairs and the same alternating matching on parallel lines, as in the certified example. It does not provide an upper comparison for a signed structured transfer in unbounded volume. Neither a fixed improving gate for every size nor the requested full parameter classification follows from these results.
