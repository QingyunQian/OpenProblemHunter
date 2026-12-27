# Compressing the energy promise onto edges crossing a partition

**PC-009652 · Partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A two-site amplification step

Write $H=m^{-1}\sum_e h_e$ with $0\le h_e\le I$ on two sites of fixed dimension $d$. Discard unused sites and suppose $m\ge1$. The promise is $E_0(H)\le a$ or $E_0(H)\ge b$, with $b\le1$ inverse-polynomially bounded below and $a$ negligible. Input entries and $b$ may be given as exact binary rationals, allowing complex entries with rational real and imaginary parts. Take **any supplied partition** into $L$ blocks of at most $t=O(\log n)$ sites. Let $B$ be the number of terms crossing between blocks, counting multiplicity, and $r$ the maximum number of crossing terms touching a block.

**Theorem.** For $B>0$ and $ma\le b/20$, a polynomial-time reduction produces a two-site problem with local dimension at most $d^t$, degree at most $\max(1,r)$ and thresholds

$$
a'=\frac mB\left(2+\frac{120r}{b}\right)a,\qquad
b'=\min\left\{1,\frac{mb}{2B}\right\}.
$$

The bound on $ma$ holds eventually in the regime of the question. The output on the main branch has exactly $B$ positive contractions, one per crossing edge, on the quotient multigraph. If a block alone rules out YES, the reduction can output a fixed NO instance. For $B=0$ the promise can be decided directly under the same hypothesis.

For a path with one term per bond, take contiguous blocks of length $t$ with a possibly shorter last block. Then $r\le2$, $B=\lfloor(n-1)/t\rfloor$, and $b'\ge\min\{1,tb/2\}$. The YES threshold remains negligible. In particular this gives logarithmic amplification up to saturation on noncommuting chains and constant amplification with a sufficiently large **constant** block size. In fixed spatial dimension $D$, a nearest-neighbor box tiled by cubes of side $s$ with one term per bond has $B/m\le 1/s$ and $r\le 2Ds^{D-1}$. One can take $s^D=O(\log n)$. Multiple terms between the same pair of blocks are allowed, as in a sum of interactions.

## Constructing the new edges

Let $F_i$ be the **unnormalized** sum of terms internal to block $i$, and set $\tau=b/20$. Test whether any $F_i-\tau I$ is positive definite. If so, $mE_0(H)>\tau$ and YES is impossible. Return the identity on two sites as a single term. Otherwise each $F_i$ has an eigenvalue at most $\tau$. If $B=0$ the tensor product of block ground states has energy at most $L\tau/m\le2\tau<b$, so return YES. Here $L\le2m$ because unused sites were discarded.

For each remaining block use the rational operators

$$
K_i=(I+F_i/\tau)^{-1},\qquad
\sigma_i=\frac{K_i^{2p}}{\operatorname{Tr} K_i^{2p}},\qquad
p=\min\{j\in\mathbb N:\ 4^j\tau\ge m d^t\}.
$$

Define a channel on the block by
$$
\mathcal R_i(\rho)=K_i\rho K_i+\operatorname{Tr}[(I-K_i^2)\rho]\sigma_i .
$$
The first branch is a filter and the second prepares a low-energy state. Their sum is completely positive and trace preserving. For each edge between $i,j$ output
$$
h'_e=(\mathcal R_i^*\otimes\mathcal R_j^*)(h_e),
$$
extending $h_e$ within the two blocks by identities. Take $H'=B^{-1}\sum_{e\ \mathrm{crossing}} h'_e$. The adjoints are unital and completely positive, so $0\le h'_e\le I$. Padding each shorter block by idle tensor factors makes dimensions uniform.

All matrix sizes are polynomial. Positive definiteness can be tested by exact leading principal minors. Inversion by minors or rational elimination, $O(\log n)$ matrix powers and traces preserve polynomial bit size. For example one may first clear common denominators of each input matrix with their product, use determinant bounds for inversion, then use a common denominator raised to $2p$ for the power. No spectral rounding convention at a cut eigenvalue is needed. The resulting threshold $a'$ is given as a factor times the input threshold, which is not needed to construct the terms.

## Energy soundness for arbitrary states

At least one eigenvalue of $K_i$ is at least $1/2$. All eigenvalues associated with $F_i>3\tau$ are below $1/4$. Their total contribution to $\operatorname{Tr}(\sigma_i F_i)$ is at most $m d^t4^{-p}\le\tau$, so the full expectation is at most $4\tau$. Since $x/(1+x/\tau)^2\le \tau/4$ for $x\ge0$,

$$
\mathcal R_i^*(F_i) = K_i F_i K_i+\operatorname{Tr}(\sigma_i F_i)(I-K_i^2)\ \le\ 5\tau I .
$$

Decode any output state $\rho$ by the product channel $\mathcal R=\bigotimes_i\mathcal R_i$, discarding idle factors. Then
$$
m E_0(H)\le m\operatorname{Tr}(H\mathcal R(\rho))
\le B\operatorname{Tr}(H'\rho)+5L\tau
\le B\operatorname{Tr}(H'\rho)+mb/2.
$$
Thus the NO bound holds for every state, even with entanglement between blocks. In the unsaturated branch this is an inequality on energies, independent of the number of terms with nonzero expectation. If the resulting lower bound exceeds one, NO was impossible on that branch.

## Completeness

On the endpoint blocks of an edge put $K=K_i\otimes K_j$. The contribution of all branches other than using the filter twice is bounded above by $I-K^2$, by applying them in the adjoint picture to $h_e\le I$. For every vector $v$ the squared norm of $h_e^{1/2}Kv$ is at most $2\|h_e^{1/2}v\|^2+2\|(I-K)v\|^2$. Since $(I-K)^2\le I-K^2$ and $I-K^2\le2(F_i+F_j)/\tau$ by the scalar resolvent inequality on the two blocks, this gives
$$
h'_e\le2h_e+\frac6\tau(F_i+F_j).
$$
Testing on an input ground state and summing, each $F_i$ is charged at most $r$ times. Positivity of the input terms now gives $E_0(H')\le a'$ in YES. In particular the map preserves zero energy exactly.

## Scope

The step uses the fraction of edges discarded as internal terms. On bounded-degree expanders this method does not in general yield growing amplification. Iterating on a path without reducing the alphabet makes the local dimension exponential in the total number of original sites merged. The arbitrary-graph, inverse-polynomial to constant, polynomial-dimension problem remains open. The statement controls the promise on the normalized minimum energy and makes no assertion about the spectral gap above a ground state.

## Tunable loss in the promise

For any efficiently given inverse-polynomial to constant $0<\delta\le1/2$, replace $\tau$ throughout by $\delta mb/(5L)$ when $L$ is nonzero. Require $ma\le\tau$, still automatic asymptotically for negligible $a$. The same filter with this new cutoff gives
$$
 b'=\min\{1,(1-\delta)mb/B\},\qquad
 a'=(m/B)(2+6r/\tau)a .
$$
Indeed the total discarded-energy budget is now $5L\tau=\delta mb$. The positive definiteness test and the power choice remain polynomial, and the $B=0$ branch has $L\tau/m=\delta b/5<b$. Thus the factor of two in the first theorem need not be paid. In particular this yields constant soundness on graph families admitting an efficiently found logarithmic-size partition with $B=O(mb)$, even for inverse-polynomial $b$.
