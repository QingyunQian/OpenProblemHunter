# Distributed Werner extensions from a filtered determinant and a converse from disjoint decoders

Qingyun Qian · [Physics Commons PC-14814](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14814)

**Scope.** Two general bounds, an exact dilute asymptotic, a strict exclusion of the antisymmetric endpoint on a family where the disjoint-subset bound is trivial, and a reduction of the reference example in [Das, Bäuml and Horodecki, Open Problem S6](https://arxiv.org/pdf/2612.02372#page=39) from 8,695 undecided integers to at most 22. The exact finite-parameter threshold in general remains open.

## 1. Statement

Let $N=p+q$, $p\ge q\ge1$, $d\ge2$, $r=d-1$, $x=q/N$ and $k=\lfloor N/q\rfloor$. Let $F$ be swap on two copies of $\mathbb C^d$. The Werner state $W_d(f)$ is determined by its invariance under $U\otimes U$ and its swap expectation $f$. Write $b_*=-f_*(d,p,q)$, so that a **construction** gives a lower bound on $b_*$ and a **converse** gives an upper bound. The infimum over all finite share dimensions need not be assumed attained.

The main bounds are
\[
 \boxed{\quad 1-\frac{\binom p r}{\binom N r}\ \le\ b_*
 \ \le\ \min\left\{1,\frac{r-1+(k-r)x}{k-1}\right\}. \quad} \tag{1}
\]
The left side is interpreted as one for $r>p$. The left endpoint for $b_*$ in (1) is achieved by a finite construction. Keep the larger of this and the previous construction $\min(1,r/(N-2q+2))$. Section 5 supplies a further strict upper bound when $r=k$ and $N>kq$.

The earlier bounds in [Proposition S17](https://arxiv.org/pdf/2612.02372#page=33) give $\min(1,\max(r/(N-2q+2),x))\le b_*\le\min(1,r/k)$. Our upper bound strictly improves $r/k$ whenever $k>r$ and $q\nmid N$. For $r=1$ both sides of (1) are $x$, and for $q=1$ they recover the ordinary threshold $\min(1,r/N)$. For fixed $d$ as $q/N\to0$ we obtain
\[
 b_*=(d-1)\frac qN+O_d\!\left((q/N)^2\right).
\]
Indeed the left side of (1) is the hit probability for $r$ fixed positions in a uniform $q$-subset, at least $rx-\binom r2 q(q-1)/(N(N-1))$ by two-term inclusion-exclusion. The upper expression for $k\ge r$ is $rx+(r-1)(1-kx)/(k-1)$, and $0\le 1-kx<x$ unless zero. This determines the first-order constant even for growing $q=o(N)$. It does not assume the fractional substitution for the extension degree discussed after Proposition S17.

## 2. Construction

The central observation is that one output of an antisymmetric state can be filtered **before** distribution. The other $d-2$ outputs remain perfect antisymmetric partners of Alice, while the last output has swap expectation exactly minus the fraction of its carriers that are read.

Take $r\le p$ first. Use $r-1$ plain shares and $M=N-r+1$ more shares. Write $y=q/M$, which lies in $(0,1]$. Introduce $d$ registers of dimension $d$ consisting of $A$, the $r-1$ plain shares and an input register $D$. Start with the unit vector
\[
 |\Omega\rangle=(d!)^{-1/2}\sum_{\pi\in S_d}\operatorname{sgn}(\pi)
 |\pi(0),\ldots,\pi(d-1)\rangle .
\]
Prepare the normalized vector proportional to $(I\otimes D_y)|\Omega\rangle$, with $D_y=\operatorname{diag}(1,\sqrt y,\ldots,\sqrt y)$ acting on the last register only. Its squared norm before normalization is $(1+ry)/d$. This is a state preparation prescription. There is no postselection in a recovery channel.

Encode $D$ isometrically into the $M$ remaining registers. Map $|0\rangle$ to the vacuum and $|i\rangle$ for $1\le i\le r$ to the normalized uniform single excitation of color $i$. Each register has dimension $d$. If the queried $q$-subset contains any plain share, output one of them. The expectation of the swap with $A$ is $-1$, since the filter and encoding commute with this swap.

If there is no plain share, decode the vacuum and the uniform single excitations on the queried subset isometrically to their labels, completing the channel arbitrarily on the orthogonal complement. Splitting the excitation inside and outside the subset shows that the induced channel from $D$ has Kraus operators
\[
 K_0=D_y,\qquad K_i=\sqrt{1-y}\,|0\rangle\langle i|\quad(1\le i\le r).
\]
This single-excitation channel is the one used for the isotropic construction in [Theorem S21](https://arxiv.org/pdf/2612.02372#page=33). The filtered determinant changes the swap calculation.

Before the filter the $AD$ reduction is the uniform mixture of the antisymmetric pairs $|ij\rangle-|ji\rangle$ for $i<j$, with common normalization. This follows by tracing the determinant over the other $d-2$ registers. Use these unnormalized pairs throughout the following calculation. After the filter their summed squared norm is $r(1+y)+r(r-1)y=r(1+ry)$. The no-loss Kraus operator combined with the filter gives $\operatorname{diag}(1,y,\dots,y)$. Its summed swap numerator is $-2ry-r(r-1)y^2$. The other Kraus operators contribute $ry(1-y)$ from the $0i$ pairs and zero from the other pairs, because the latter yield orthogonal labels on the two sides. Thus the decoded swap expectation is
\[
 \frac{-2ry-r(r-1)y^2+ry(1-y)}{r(1+ry)}=-y . \tag{2}
\]

Randomly permute the $N$ labeled shares uniformly, carrying their role labels along as classical registers. Every subset can tell whether it contains a plain share, and the construction is permutation invariant. It suffices to mark the two types of shares and to choose a plain share uniformly when several occur. Also average over a common $U\otimes U$, rotating $A$ before distribution and letting the decoder rotate its output by the same $U$ using a classical label in every share. The averaged pre-twirl output is identical for every queried subset. Its Haar twirl is in the convex hull of a compact orbit of trace-one Hermitian matrices on $\mathbb C^{d^2}$. By Carathéodory at most $d^4$ labels suffice exactly. Hence share dimension $2d^5$ suffices at this endpoint.

The symmetric decoded swap is
\[
 -1+\frac{\binom Mq}{\binom Nq}(1-q/M)
 =-1+\frac{\binom{N-r}q}{\binom Nq}
 =-1+\frac{\binom p r}{\binom N r}.
\]
For $r>p$ one can put $p+1$ antisymmetric partners of Alice in fixed positions using an embedded determinant of size $p+2\le d$. Every queried subset intersects them, so the symmetrization and twirl give $f=-1$. Finally classical mixing with the twirl of $|00\rangle$ gives all larger $f$ up to one.

## 3. Disjoint decoders and the variance inequality

For any finite realization give each $q$-set $S$ its own fresh pure ancillas, including a $d$-dimensional output. Dilate its decoder to a unitary $U_S$ on the shares in $S$ and its own ancillas, extending the Stinespring isometry on the initial subspace to a unitary. On the enlarged space put
\[
 T_S=U_S^* F_{A,B_S} U_S .
\]
These are Hermitian unitaries. Their mean $\bar T$ has expectation $f$ on the padded original extension. For disjoint sets all corresponding decoder unitaries commute and act away from $A$, hence the $T_S$ for that family are simultaneously conjugate to ordinary star swaps with the same hub $A$. This does not assume simultaneous decoding on intersecting sets.

For vectors $v_S$ indexed by $q$-sets let $\bar v$ be their mean and $\sigma^2=\mathbb E\|v_S-\bar v\|^2$. For a uniform ordered pair of disjoint sets,
\[
 \mathbb E_{\perp}\operatorname{Re}\langle v_S,v_T\rangle
 \ge \|\bar v\|^2-\frac{q}{N-q}\sigma^2 . \tag{3}
\]
Indeed let $P$ be normalized disjointness averaging and $V_j$ the span of the indicator functions $h_I(S)=\mathbf1_{I\subseteq S}$ for $|I|=j$. These spaces are nested by summing over extensions of $I$, and $V_q$ is the whole function space. Direct counting gives
\[
 Ph_I(S)=\frac{(q)_j}{(N-q)_j}\sum_{J\subseteq I}(-1)^{|J|}h_J(S),
\]
where $(a)_j$ is the falling factorial. Thus on $V_j\ominus V_{j-1}$ the eigenvalue is $(-1)^j(q)_j/(N-q)_j$ by self-adjointness. For $j\ge1$ this is at least $-q/(N-q)$. Apply this Kneser graph inequality to centered vectors componentwise to obtain (3).

For a uniform ordered packing $S_1,\ldots,S_k$ of disjoint $q$-sets, every ordered pair has the law in (3). Consequently
\[
 \mathbb E\left\|\sum_{i=1}^k v_{S_i}-k\bar v\right\|^2
 \ge k\delta\,\sigma^2,\qquad
 \delta=1-(k-1)\frac{q}{N-q}=\frac{N-kq}{N-q}. \tag{4}
\]
The positive variance forced by the unfilled positions is the part lost by taking just one disjoint packing.

## 4. The converse in (1)

Take a unit eigenvector $\psi$ for the **smallest** eigenvalue $a$ of $\bar T$ on the entire enlarged space. It need not be a physical initialization of the ancillas. This is harmless since $a\le f$ and the disjoint-swap identities hold on that entire space. In (4) take $v_S=T_S\psi$, so $\bar v=a\psi$ and $\sigma^2=1-a^2$.

For each packing let $J=\sum_i T_{S_i}$. One has $-rI\le J\le kI$. Indeed for any vector, simultaneously conjugate the $k$ decoders, discard spectators, average the order of the $k$ partners and twirl. This gives an ordinary $k$-extension with swap expectation $\langle J\rangle/k$. Apply the ordinary bound $-\min(1,r/k)$, supplied in the problem and proved in [Theorem S20](https://arxiv.org/pdf/2612.02372#page=32). Thus $(J+rI)(kI-J)\ge0$. Since $\mathbb E\langle J\rangle=ka$ this gives
\[
 k\delta(1-a^2)
 \ \le\ \mathbb E\|(J-ka)\psi\|^2
 \ \le\ k(1-a)(ka+r).
\]
For $a<1$ divide by $k(1-a)$ and use $k-\delta>0$ to get
\[
 f\ge a\ge-\frac{r-\delta}{k-\delta}
       =-\frac{r-1+(k-r)x}{k-1}.
\]
The case $a=1$ is immediate. Taking the infimum and using $f\ge-1$ proves the right side of (1). Both inequalities are uniform over the dimension of the shares.

## 5. A strict gap when $d=k+1$ and $N>kq$

At $r=k$ the upper bound in (1) is one. We can still **exclude even a sequence approaching** the antisymmetric endpoint for $N>kq$. Write $\eta=1+f$, $b=q/(N-q)$, $c=d/(d^2-1)$. We claim for $r=k$ that
\[
 \boxed{\quad \eta\ge
 \frac{(k+1)[1-(k-1)b]}{k^2 c[\,4+2(1+b)/k\,]} .\quad} \tag{5}
\]
The argument makes no assertion of attainability at divisibility.

Purify the padded physical extension to a unit vector $\Psi$ with a spectator. Take a Hermitian traceless basis $G_l$, $1\le l\le d^2-1$, normalized by $\mathrm{Tr}(G_l G_j)=d\,\delta_{lj}$. The completeness relations are
$\sum_l G_l\otimes G_l=dF-I$ and $\sum_l G_l^2=(d^2-1)I$, by including the identity in a Hilbert–Schmidt basis and then subtracting it. Use the direct sum vectors
\[
 v_S=(U_S^*G_l^{B_S}U_S\Psi)_l/\sqrt{d^2-1},\qquad
 v_A=(G_l^A\Psi)_l/\sqrt{d^2-1}.
\]
They have norm one. The hub overlap is $y=\langle v_A,\bar v\rangle=(df-1)/(d^2-1)=-1/k+c\eta$. For disjoint partners let $g$ be the mean expectation of their mutual swap after simultaneous decoding. Then their mean vector overlap is $z=(dg-1)/(d^2-1)$. Inequality (3) implies
\[
 z\ge (1+b)\|\bar v\|^2-b\ge (1+b)y^2-b.
\]

For three $d$-level registers the swap inequality
\[
 I+F_{12}\le 2(2I+F_{A1}+F_{A2})
\]
follows by splitting the permutation action of $S_3$. On the trivial and sign representations it is scalar. On the two-dimensional standard representation the sum of the three swaps is zero, and the difference of the right and left sides is $3(I-F_{12})\ge0$. Thus $1+g\le4\eta$, giving $z\le-1/k+4c\eta$. Combine the bounds and drop the nonnegative quadratic term in $\eta$ on the lower side to obtain (5). This gives a strict gap even when every disjoint packing separately admits a pure determinant.

## 6. Applications and limits

For $(d,p,q)=(3,3,2)$ the construction and (5) give
\[
 -15/17\le f_*(3,3,2)\le-7/10
\]
in place of $[-1,-2/3]$. In particular the unbounded share dimension cannot recover the completely antisymmetric endpoint even in the limit.

Consider now the reference $W_8(-1/181)$ in [Theorem 3 and Open Problem S6](https://arxiv.org/pdf/2612.02372) at $q=8$. The interval quoted in S6 is $1441\le p\le10135$. Here $r=7$. For (2) and the plain-share scheme together the criterion is
\[
 181\binom p7\le 180\binom{p+8}7.
\]
It holds at $p=10106$ and fails at $10107$. The ratio of the binomial coefficients increases with $p$, or one may simply discard excess shares of a larger extension. Thus every $p\le10106$ in the question is achievable.

For $p=10129$ we have $k=1267$, and the upper bound on $b_*$ is $3939/712969=1/181-10/129047389$. Therefore the reference is impossible there, and also at every larger $p$ by discarding shares. The remaining interval is
\[
                       10107\le p\le10128 .
\]
This decides 8,673 of the 8,695 previously listed integers without deciding the remaining 22. For example at $p=10128$ the converse equals $1/181$, so it cannot exclude the target. No claim of attainment at the unknown threshold is intended.

## Attribution

The ordinary Werner threshold, the old distributed bounds, the single-excitation transmission mechanism, finite twirling, and the numerical reference problem are taken from [Das, Bäuml and Horodecki, arXiv:2612.02372](https://arxiv.org/abs/2612.02372), especially Section S10 and Open Problem S6. The use of disjoint-set graphs for monogamy has precedent in [Castro-Landolt, Ahmed and Smith](https://arxiv.org/abs/2611.30902), cited there as reference 40. Equations (3) and (4) have elementary derivations above. The construction here combines a biased last leg of the determinant with the single-excitation channel. The converse applies the disjointness variance to dilated swaps and also to traceless operator vectors.
