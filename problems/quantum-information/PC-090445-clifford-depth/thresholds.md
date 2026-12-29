# PC-90445 · Logical Pauli information at different correction weights

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** Consider any Clifford encoder in [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3533). Look at a single-qubit Pauli immediately before or after a gate and propagate it through all remaining gates. Assign it the minimum weight of an output Pauli with the same syndrome. We give rank and distance conditions on the changes of this number, including quantitative restrictions on any linear-size encoder. These statements extend to arbitrary stabilizer codes. A superlinear bound follows in a restricted class of circuits. The unrestricted existence question remains open.

## 1. A rank bound for every threshold

Ignore phases and work with binary Pauli vectors. Write $S$ for the output stabilizer space, $N=S^\perp$ for its symplectic orthogonal and $H$ for the syndrome map with kernel $N$. Write $d$ for the code distance. Use the Clifford encoder to identify the input logical Pauli space $\mathcal L=\mathbb F_2^{2k}$ with $N/S$. Extra initialized and restored ancillas can be included by adjoining their single-qubit stabilizers to $S$, which leaves $k,d$ unchanged. In the problem there are no such extra ancillas.

For a Pauli $p$ set

$$
\delta(p)=\min\{|r|:Hr=Hp\}=\operatorname{dist}(p,N).
$$

At a gate on one or two wires take the input $X,Z$ basis elements on those wires and express their gate images in the output $X,Z$ bases. Propagate every basis element involved to the end, applying the gate itself for an input basis element. For each input basis element this gives a relation

$$
p_0=p_1+\cdots+p_j,\qquad 1\le j\le4.
\tag{1}
$$

There are at most four such relations per gate. The weights used below refer to the final Paulis in (1), including any cancellations due to later gates. They need not coincide with sizes of graph light cones.

Fix a real number $t$ with $1\le t<d/5$. Call terms of (1) small when $\delta(p_i)\le t$. Let $m_t$ count the relations containing both small and other terms, termed mixed. List all of them in circuit order.

**Theorem 1.** There are binary linear maps

$$
F:\mathcal L\longrightarrow\mathbb F_2^{m_t},\qquad
\Lambda:\mathbb F_2^{m_t}\longrightarrow\mathcal L,\qquad
R:\mathbb F_2^{m_t}\longrightarrow\mathbb F_2^{2n}
$$

such that

$$
\Lambda F=I,\qquad HRF=0,\qquad [RFx]_{N/S}=x,\qquad
\max_i |R e_i|\le4t .
\tag{2}
$$

The maps $\Lambda,R$ come from the small terms of the same relations. In particular $F$ generates a classical binary linear code of dimension $2k$ and distance at least $\lceil d/(4t)\rceil$. Consequently

$$
m_t\ \ge\ 2k+\lceil d/(4t)\rceil-1 .
\tag{3}
$$

**Proof.** For each small $p$ choose a minimum-weight correction $r(p)$ with the same syndrome. Its class in the full Pauli quotient by $S$ is independent of the choice, since any two such corrections differ by a member of $N$ of weight at most $2t<d$. Put $\ell(p)=[p+r(p)]_{N/S}$. On the remaining Paulis define both $r(p),\ell(p)$ as zero. We use the following two assignments of labels to every wire basis element with propagated output $p$,

$$
\ell(p)\in\mathcal L,\qquad r(p)+S\in\mathbb F_2^{2n}/S .
$$

If all terms of a relation are small, the sum of their corrections lies in $N$ and has weight at most $5t<d$. It is a stabilizer. Both labels therefore sum to zero in their respective quotients. The same holds if none is small.

For a mixed relation put the sum of its logical labels in the corresponding column of $\Lambda$ and the sum of its actual corrections in the corresponding column of $R$. At most four terms are small. For a logical input $x$, track the coefficients of its propagated Pauli in the physical $X,Z$ basis at every time. The row of $F$ for a mixed relation records the coefficient of its input basis element just before that gate. This is linear in $x$.

At a cut take the sum of the basis labels weighted by these coefficients. The change across a gate is exactly the sum of the relation-label defects times the input coefficients, by the binary Clifford transformation. Initially the two sums are $x,0$ because the initialized ancillas have zero coefficients and the input logical basis elements propagate to elements of $N$. Finally they are $0,[\operatorname{Enc}(x)]$ since a physical $X$ or $Z$ can serve as its own weight-one correction, equivalent modulo $S$ to the chosen minimum correction. Here $\operatorname{Enc}(x)$ denotes the encoded logical Pauli. Telescoping gives (2), including $HRF=0$ as $S\subseteq N$. For $x\ne0$, $RFx$ is a nontrivial logical Pauli, so $d\le4t|Fx|$. The Singleton bound for the resulting binary linear code gives (3). $\square$

## 2. A gate count with a restriction on propagation

For a gate $g$ let $a_g,b_g$ be the smallest and largest values of $\max(1,\delta(p))$ among its propagated input and output basis operators. Integrating (3) in $d\log t$ from $1$ to $d/5$, a mixed relation at $g$ contributes at most $\log(b_g/a_g)$. Thus for $d>5$,

$$
4\sum_g\log(b_g/a_g)\ \ge\ 2k\log(d/5).
\tag{4}
$$

In particular, for a family with constant rate and linear distance, if the maximum ratio is at most $L(n)>1$, the gate count is $\Omega(n\log n/\log L(n))$. A uniformly bounded ratio forces $\Omega(n\log n)$ gates, and even $L(n)=n^{o(1)}$ precludes linear size. The bound is independent of depth.

There is a version omitting the one-qubit gates entirely. At every wire segment between two-qubit gates use an $X,Z$ frame transported through the intervening one-qubit Cliffords. Then a one-qubit relation has identical propagated labels at its two ends. At a two-qubit gate its allowed input and output frame choices each consist of two distinct nonidentity single-qubit Paulis on each wire, so the same proof works. Bounding the ratio over all three single-qubit Paulis on either side of each two-qubit gate is sufficient.

## 3. Separated scales in linear-size encoders

Assume $k\ge R_0n$, $d\ge d_0 n$ and at most $Cn$ gates for constants $R_0,d_0,C>0$. Fix $0<a<b<1$ and $0<\varepsilon<R_0$. There is a constant $\gamma>0$ such that for every sufficiently large $n$ some $t\in[n^a,n^b]$ and subspace $\mathcal L'\subseteq\mathcal L$ of dimension at least $2k-\varepsilon n$ have the following property.

**Theorem 2.** The identities (2) restricted to $\mathcal L'$ hold using only relations whose terms have correction weights

$$
\delta(p)\le t n^{-\gamma}\quad\text{or}\quad
\delta(p)\ge t n^\gamma,
$$

with **both** ranges present. The column bound improves to $4t n^{-\gamma}$. There are $\Omega(n)$ distinct such gates. Among them $\Omega(n)$ gates have a term in the first range with nonzero logical label, and the labels of the first-range terms span a space of dimension at least $2k-\varepsilon n$. The corresponding map $F$ on $\mathcal L'$ has minimum nonzero weight at least $d n^\gamma/(4t)$.

**Proof.** Choose $\log_n t$ uniformly in $[a,b]$. Each term of positive correction weight has probability at most $2\gamma/(b-a)$ of lying strictly between the two bounds. Weight zero always lies in the first range. There are at most $20Cn$ occurrences of terms in gate relations. Choose $\gamma<a/2$, $\gamma<(1-b)/2$ and $40C\gamma/(b-a)<\varepsilon$. Some threshold has fewer than $\varepsilon n$ relations with an intermediate term. Restrict to the common kernel of their input coefficient functionals. All such relations then make zero contribution to the telescoping argument. The dimension loss is at most their number. The remaining mixed relations have the asserted separation and column bound. Their summed logical labels have rank at least $\dim\mathcal L'$, giving the count and span assertions. The last claim follows from the weight argument in Theorem 1. $\square$

If desired the separated terms may be located on opposite sides of the same gate. In (1), if $p_0$ is small then some output term is large. If $p_0$ is large and some term is small, that term is on the output side. A small term with nonzero logical label on the output side and a small input also requires a large term somewhere in the relation, though it may be on the same side as that output term.

## 4. Syndrome rank of the short corrections

In Theorem 2 let $s=4t n^{-\gamma}$ and let $R$ contain just the retained columns. There is a set $J$ of at least $2k-\varepsilon n$ such columns independent in the full Pauli quotient by $S$. Indeed (2) gives at least that much rank in the quotient. Every nonzero binary dependence of the syndrome columns of $R_J$ then has weight at least $d/s$, since the corresponding sum of corrections is in $N$ and is nonzero modulo $S$. For $l=\lfloor(\lceil d/s\rceil-1)/2\rfloor$ it follows that

$$
\operatorname{rank}(HR)
\ge \log_2\sum_{j=0}^{l}\binom{|J|}j
=\Omega(n^{1-b+\gamma}\log n).
\tag{5}
$$

Indeed all sums of at most $l$ syndrome columns from $J$ are distinct. Here $d/s=\Omega(n^{1-b+\gamma})$, while $d/s=O(n^{1-a+\gamma})=o(n)$, and $\binom{|J|}{l}\ge(|J|/l)^l$. For LDPC checks with at most $w$ incidences per qubit, each column of $HR$ has weight at most $w s$. The lower bound (5) concerns a subspace of short corrections tied to the same gates as the logical labels. It does not assume local testability.

## 5. Scope

These conditions apply to all unitary Clifford encoders under the hypotheses, including circuits without a Tanner presentation. They concern the output Paulis of individual gate wires. The earlier [#12713](https://github.com/OpenRSI-Foundation/physics-commons/issues/12713) treated the number of sparse-forward factors in a Tanner inverse. A two-qubit gate can mix a wire requiring a large correction with one requiring none. Such a gate can be counted at many thresholds. Thus (4) does not give an unrestricted superlinear gate bound. The results leave open the simultaneous $O(n)$-size and $O(\log n)$-depth goal of [PC-90445](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90445).

## 6. Finite checks

Run [the standard-library test](check_thresholds.py) with Python 3.10 or newer and assertions enabled. The [saved output](threshold_checks.txt) uses Python 3.12.3. The example is the generalized Shor code on $r$ rows of $r$ qubits, with checks $ZZ$ on adjacent positions within a row and $X$ on all positions of two adjacent rows. An operator commuting with all checks has constant $X$ pattern in each row and the same $Z$ parity across rows. Its logical labels are the parity of full $X$ rows and the common $Z$ parity. These conditions give distance $r$ and one encoded qubit.

For a prescribed syndrome, each row's $X$ vector is determined up to complementation, and the $Z$ row parities are determined up to one common bit. For either choice of that bit, the lighter $X$ vector in a row minimizes the row support. An odd $Z$ parity can use an already occupied site, or one new site if necessary. The test cross-checks this minimum over all $4^9$ Paulis for $r=3$. For $r=11,21$ it applies this rule to the propagated wire Paulis, including additional mutually inverse pairs of two-qubit Clifford gates. It verifies all input logical Paulis in (2), checks (3), records the syndrome rank and detects a dropped active label and a dropped active correction at each integer threshold in range. These are finite tests of the identities. This Shor family has vanishing rate and does not supply a construction for the problem.
