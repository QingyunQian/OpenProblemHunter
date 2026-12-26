# Strict improvement by collective degradable Pauli flags

## Result

In the exact pure-flag model of [PC-11439](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11439), for **every** $2/3\le p<1$,
\[
 \boxed{\qquad B_1(p)>0,\qquad
 0\le B_k(p)\le\frac{\log_2(k+1)+\log_2 e}{k}.\qquad} \tag{1}
\]
Consequently $B_k(p)<B_1(p)$ for every sufficiently large finite $k$, answering the existence question. In particular one can fix $p=2/3$. The threshold on the block length here is existential. The result concerns the infima within the prescribed representation. The original qubit depolarizing channel already has zero capacity in this range.

The two sides of (1) need different arguments. For the upper bound, a deterministic label assigned to each string suffices. For the strict lower bound we must allow arbitrary **nonorthogonal** flags and all degrading channels.

## 1. Capacity of a degradable flagged Pauli channel

Use base-two entropy. Denote the four Pauli labels by $0,1,2,3$ with $0$ denoting the identity. Write
\[
 a=1-3p/4,\quad b=p/4,\quad \pi=(a,b,b,b).
\]
For strings use $p_s=\prod_i\pi_{s_i}$, $P_s$ the Pauli product and $f_s$ the unit flag. Use the isometry
\[
 |\psi\rangle\mapsto\sum_s\sqrt{p_s}\, P_s|\psi\rangle\,|f_s\rangle\,|s\rangle_E .
\]
The receiver channel $\mathcal N$ outputs the quantum system and flag. Write $\mathcal M$ for the environment channel. For any degradable such extension,
\[
 Q(\mathcal N)= k+S\left(\sum_s p_s |f_s\rangle\langle f_s|\right)-k H(\pi). \tag{2}
\]
Indeed we use the single-letter capacity theorem for degradable channels and concavity of their coherent information (see [Cubitt, Ruskai and Smith](https://arxiv.org/abs/0802.1360), [Yard, Devetak and Hayden, Sec. 7.3](https://arxiv.org/pdf/quant-ph/0501045#page=35) and the [flagged-extension treatment](https://arxiv.org/abs/2008.02461)). Pauli conjugation of the input preserves both output entropies: on the receiver it acts by the same Pauli, on the environment by the diagonal commutation signs. Averaging gives a maximizing maximally mixed input. There the receiver state factors and the environment is diagonal by Pauli orthogonality. This proves (2). The coherent information is nonnegative on all inputs since it is concave and zero on pure states.

## 2. Collective flags from a cover by products of pairs

A box here is $R_1\times\cdots\times R_k$ with each $R_i$ an unordered pair of different Pauli labels. Assign each string to **one** box containing it. The assignments need not use every box. Use one orthonormal flag basis vector per used box and give that same vector to every string assigned to it.

**Degradability for any such assignment.** The environment is block diagonal in the assigned classes by flag orthogonality. In one class fix the product of the first Pauli in each pair, denoted $U$. After applying $U^\dagger$ to the output, the errors in the class are diagonal unitaries $D_s$ in a common product basis: at each site there is just identity or one fixed unitary. Write $D_s|j\rangle=d_s(j)|j\rangle$ in this basis. Conditional on the class let $w_s$ be the normalized error probabilities. The corrected receiver has diagonal $\rho_{jj}$ when the input is $\rho$ in this basis. Measure it in the basis and, on outcome $j$, prepare
\[
 |\eta_j\rangle=\sum_{s\text{ in class}}\sqrt{w_s}\,d_s(j)|s\rangle_E .
\]
The result has entries $\sqrt{w_s w_t}\,\mathrm{Tr}(D_s\rho D_t^\dagger)$, exactly the conditional complement. The flag measurement already gives the required class probabilities. Thus the full procedure is a single CPTP degrading channel. Arbitrary subsets of boxes work, even if the original Pauli matrices in a pair anticommute.

**Low entropy of the assignment.** For one coordinate choose each pair $\{0,i\}$ for $i>0$ with probability $2a/3$, and each of the three pairs of nonzero labels with probability $(1-2a)/3$. These are nonnegative, sum to one, and the probability of containing a given label $j$ is $2\pi_j$. Choose the $k$ pairs independently. A fixed string $s$ is covered with probability $2^k p_s$.

Draw an infinite independent list of boxes, independently of the error string $S\sim\pi^{\otimes k}$. Let $J$ be the first covering index. Almost surely some finite prefix covers **all** strings, since each of finitely many strings has strictly positive hit probability. For a fixed list use $J$ as the deterministic orthogonal flag. Repeated boxes after their first occurrence cannot get a new string.

Before fixing the list, conditional on the weight $W=\#\{i:S_i\ne0\}$, $J$ is geometric on $1,2,\ldots$ with success probability $r=2^k a^{k-W}b^W$. Its entropy is at most $-\log_2 r+\log_2 e$, since $-(1-r)\ln(1-r)\le r$, also by continuity at $r=1$. Therefore
\[
 \mathbb E_{\rm list} H(J\mid\text{fixed list})
 \le H(J)\le H(W)+H(J\mid W)
 \le \log_2(k+1)+k(H(\pi)-1)+\log_2 e .
\]
Here the first inequality is concavity of Shannon entropy, or conditioning reduces entropy. Thus a finite covering prefix exists with assignment entropy at most this last bound. In fact there are only finitely many partitions of the finite string set, and deleting unused indices does not change entropy. There is no shared randomness or mixed flag in the resulting channel. Equation (2) now gives (1)'s upper bound.

## 3. If a one-use minimum were zero

We give details since it would not suffice to compare just orthogonal flag partitions. The four flags span at most four dimensions, so they may be isometrically embedded in a fixed four-dimensional flag space. Degradability is unchanged, by extending an inverse compression arbitrarily off its support. The product of the four unit spheres and the set of Choi matrices of degrading channels in these fixed dimensions is compact. The equation $\mathcal M=\mathcal D\mathcal N$ is closed and (2) is continuous. The feasible set is nonempty (distinct orthogonal flags work). The infimum is attained.

Suppose a feasible one-use channel has zero capacity. Its coherent information then vanishes on every input. Write $r$ for the flag span dimension and restrict the receiver to $\mathbb C^2\otimes\mathbb C^r$. At the central input the two states are
\[
 Y=\tfrac I2\otimes\sum_j\pi_j |f_j\rangle\langle f_j|,
 \qquad D=\mathrm{diag}(a,b,b,b).
 \tag{3}
\]
They are faithful. If $r=1$, (2) is negative since $H(\pi)>1$ (all probabilities are at most $1/2$ and some are strictly smaller). This is impossible.

If $r\ge3$, there is a partition of the four labels into two pairs with linearly independent flags within each pair. Indeed no ray occurs more than twice and a repeated ray can be paired with the other two. Every pairing of Pauli labels is the splitting into $\{0,i\}$ and the remaining pair for some $i$. On an eigenvector of $P_i$ the two pairs give orthogonal qubit outputs. The receiver state thus has rank four. The environment also has rank four since the joint output on a pure input is pure. Mix this input with weight $t$ of $I/2$. The receiver entropy has a strictly positive $t\log_2(1/t)$ coefficient, since the central state fills its nonzero kernel of dimension $2r-4$. The environment entropy varies by $O(t)$, a contradiction. Explicitly, in a mixture $(1-t)\rho+t\sigma$ with $\sigma>0$ the eigenvalues emerging from the kernel are between $t\lambda_{\min}(\sigma)$ and $t\|\sigma\|$, and all initially positive eigenvalues change by $O(t)$.

Thus $r=2$. We distinguish connected and disconnected overlap graphs. Its vertices are the four labels and $i,j$ are adjacent if $\langle f_i,f_j\rangle\ne0$.

## 4. Connected overlap graph forces incompatible spectra

The degrading channel $\mathcal D$ must be reversible on the receiver output family. Indeed for any ensemble with average input $I/2$ the Holevo information loss under $\mathcal D$ equals the central coherent information minus the average coherent information, hence is zero. The loss is a weighted sum of nonnegative relative entropy losses with reference state $Y$. In particular one may use opposite small Bloch perturbations on each of the three axes. By the [Petz equality theorem, reviewed in Jenčová, pp. 1 and 6](https://arxiv.org/pdf/2303.11707), a **common** recovery channel $\mathcal R$ determined by $\mathcal D,Y$ reverses these states and the center. By linearity it recovers the full family from the complement.

Consequently $F=\mathcal D\mathcal R$ on the environment fixes $D$ and $\mathcal M(P_i)$ for the three nonidentity Paulis. Normalize it to the unital CP map
\[
 \Phi(Z)=D^{-1/2}F(D^{1/2}ZD^{1/2})D^{-1/2}.
\]
It preserves $\mathrm{Tr}(D\,\cdot)$ and fixes
$T_i=D^{-1/2}\mathcal M(P_i)D^{-1/2}/2$.
Entry $s,t$ of $T_i$ is
$\langle f_t,f_s\rangle\,\mathrm{Tr}(P_sP_iP_t^\dagger)/2$
with the ordinary bra-ket convention. Each row has just one possible nonzero position, where the product of the labels $s,i$ modulo phase equals $t$. Each overlap edge occurs in such a matrix.

We include the algebra argument. The fixed space $\mathcal A$ of $\Phi$ is a unital star algebra. For a fixed $Z$, Schwarz gives $\Phi(Z^\dagger Z)\ge Z^\dagger Z$ and equality follows by the faithful invariant state. Similarly for $ZZ^\dagger$. Thus fixed elements multiply through $\Phi$ on either side (in a Stinespring representation $\Phi(X)=V^\dagger\pi(X)V$, equality gives $(I-VV^\dagger)\pi(Z)V=0$ and likewise for $Z^\dagger$). Also $D Z D^{-1}$ is fixed: use the invariant weighted inner product. For every $X$,
\[
 \mathrm{Tr}(D\,\Phi(X)\, D Z D^{-1})
 =\mathrm{Tr}(D Z\,\Phi(X))
 =\mathrm{Tr}(D Z X)
 =\mathrm{Tr}(D X\,D Z D^{-1}).
\]
Taking $X$ to be an adjoint shows that $D Z D^{-1}$ is fixed by the weighted Hilbert-space adjoint of $\Phi$. Since $\Phi$ is a contraction by Schwarz, it has the same fixed vectors as its adjoint, by equality in Cauchy–Schwarz. This proves the invariance.

Conjugation by $D$ has three distinct eigenvalues $1,a/b,b/a$ since $p<1$. Projecting $T_i$ onto the $a/b$ eigenspace by a polynomial gives a nonzero multiple of the matrix unit $|0\rangle\langle i|$ whenever $0,i$ are adjacent. From $|0\rangle\langle j|$ multiply on the right by the appropriate $T_i$ to reach $|0\rangle\langle l|$ along any edge $j,l$. Connectivity, adjoints and products now give every matrix unit. Thus $\Phi$ and $F$ are identities.

Both the receiver and environment have dimension four. Since $\mathcal D\mathcal R$ is identity, $\mathcal R$ takes four mutually orthogonal pure states to states with mutually orthogonal supports by trace-distance contractivity. All four must have rank one. Apply this to the eigenbasis of $D$. Then $Y=\mathcal R(D)$ has the same spectrum as $D$. This contradicts (3), since $Y$ has even eigenvalue multiplicities and $a$ is simple.

## 5. Disconnected overlap graph

The components span orthogonal spaces. At $r=2$ there must be exactly two groups, each consisting of flags on a single ray. Flag phases can be absorbed into the environment basis.

For groups of size two each, (2) reads $1-H(\text{label}\mid\text{group})>0$, because the pair containing label zero has unequal weights.

For groups of sizes one and three, let $s$ be the probability of the singleton. In the triple choose two of the labels having weight $b$ each. Choose the input as an eigenvector of the nonidentity Pauli corresponding to their relative product. Those two errors give the same output ray, orthogonal to the ray for the third error. The singleton is in the opposite group and has its own flag. Now mix the two opposite eigenstates with probabilities $1-t,t$.

On the receiver the singleton contributes $s$ to the coefficient of $t\log_2(1/t)$ and the full-rank triple qubit block contributes zero. On the environment the singleton block is constant. The selected pair in the triple gives a two-by-two block with diagonal $b,b$ and off-diagonal modulus $b|1-2t|$, since the relative Pauli has opposite eigenvalues on the two inputs. All cross entries to the third member vanish, and its diagonal stays constant. Thus the environment coefficient is $2b$. Zero coherent information requires $s=2b$. If $s=b$ this is impossible. If $s=a$, it forces $b=1/5$. But (2) then gives $1-(3/5)\log_2 3>0$ since $27<32$.

Every case contradicts zero. Compactness proves the strict one-use gap and Section 2 then proves finite-block strict improvement. The argument does not determine the first improving block length or decide strictness for $p<2/3$.
