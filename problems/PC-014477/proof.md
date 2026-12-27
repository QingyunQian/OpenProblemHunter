# A purity constraint on every qubit layer of AME(8,6)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Statement and scope

Fix any local unitary identifications of the eight six-level systems with
$\mathbb C^2\otimes\mathbb C^3$. Let $\lambda_1\ge\lambda_2\ge\cdots$ be
the **squared** Schmidt coefficients across the eight qubits versus the
eight qutrits. Every AME(8,6) would satisfy

$$
\lambda_1\le\frac3{16},\qquad
\sum_i\lambda_i^2\le \frac{203-25\sqrt{57}}{80}<0.178177.
$$

In particular, every such split must have Schmidt rank at least six.
At rank six it must also satisfy $\lambda_6\ge(\sqrt{57}-7)/8$.
The first bound alone would allow the spectrum $(3,3,3,3,3,1)/16$ of
purity $23/128$. Both additional restrictions exclude that spectrum.

These are necessary conditions. The existence question in PC-14477 remains
open. There is no restriction on phases, support, symmetries, or the form
of the Schmidt vectors. In fact we prove the spectral constraints for every
four-uniform eight-qubit density matrix $\rho$. The application follows
by tracing out the qutrit layers in each four-site marginal $I/6^4$,
which gives $I/2^4$. The eigenvalues of $\rho$ are the squared Schmidt
coefficients by purity of the full state.

## An operator identity

Use unphased Hermitian Pauli strings $E$ and write $\mathcal E_j$ for
those of weight $j$. Put $J=Y^{\otimes8}$ and $\widetilde N=JN^TJ$.
For positive matrices $M,N$, possibly unnormalized, put

$$
B_j(M,N)=\sum_{E\in\mathcal E_j}\operatorname{tr}(MENE),\qquad
S_j(M,N)=B_j(M,\widetilde N),\qquad
f=\tfrac18(3B_1+B_2+4S_0+2S_1).
$$

These forms are nonnegative on positive pairs. They are symmetric by
cyclicity and self-adjointness of the spin flip for the trace pairing,
using $\widetilde{ENE}=E\widetilde N E$. The spin flip multiplies a
weight-$w$ Pauli by $(-1)^w$.

Set $q=3/16$. Four-uniformity implies the exact identity

$$
f(M,\rho)=\operatorname{tr}\big[M(qI-\rho)\big]. \tag{1}
$$

Indeed, $\rho$ has no Pauli terms of weights one through four. For each
remaining weight $w$, the map $N\mapsto\sum_{E\in\mathcal E_j}ENE$
acts by the coefficient $k_j(w)$ of $x^j$ in
$(1+3x)^{8-w}(1-x)^w$. At each nonidentity position, one of the three
single-site Paulis commutes and two anticommute. Thus the multiplier for
the map paired with $M$ on the left of (1) is

$$
\frac{3k_1(w)+k_2(w)+(-1)^w(4+2k_1(w))}{8}.
$$

It equals $47$ for $w=0$ and $-1$ for $w=5,6,7,8$. Since the identity
component is $I/256$, this proves (1). In particular $\rho\le qI$ by
testing rank-one $M$.

## A two-copy estimate

Define
$A_j(M)=\sum_{E\in\mathcal E_j}(\operatorname{tr}ME)^2$
and $A=(3A_1+A_2)/8$. For every positive $M$ with
$t=\operatorname{tr}M$ and $U=\operatorname{tr}M^2$, we claim

$$
f(M,M)\le A(M)+\tfrac12 U+\tfrac72(t^2-U). \tag{2}
$$

Let $F_i$ exchange the two copies at site $i$, $F=\prod_i F_i$,
and $\Pi_r$ project onto the simultaneous sectors with exactly $r$
antisymmetric site pairs. Write $p_r=\operatorname{tr}[(M\otimes M)\Pi_r]$.
Then $\sum p_r=t^2$ and $\sum(-1)^r p_r=U$.

To compute the ordinary terms, use $X\otimes X+Y\otimes Y+Z\otimes Z=2F_i-I$
on one pair. Consequently $\sum_{E\in\mathcal E_j}E\otimes E$ has
eigenvalue $h_j(r)=[x^j](1+x)^{8-r}(1-3x)^r$ in sector $r$.
Taking its expectation against $M\otimes M$ yields $A_j(M)$.
Inserting the global swap in the trace yields $B_j(M,M)$, by
$\operatorname{tr}[(C\otimes D)F]=\operatorname{tr}(CD)$.

For the shadow terms, vectorize a matrix $C$ as
$|C\rangle\rangle=\sum_{a,b}C_{ab}|a\rangle|b\rangle$. Then

$$
\langle\langle EJ|(M\otimes M)|EJ\rangle\rangle
=\operatorname{tr}[(EJ)^\dagger M(EJ)M^T]
=\operatorname{tr}(ME\widetilde M E).
$$

Locally, $Y/\sqrt2$ vectorizes to a unit singlet and the three
$PY/\sqrt2$, $P=X,Y,Z$, vectorize to an orthonormal triplet basis.
Thus the normalized vectors for weight $j$ form an orthonormal basis
of $\Pi_{8-j}$, and $S_j(M,M)=256p_{8-j}$.

In $f(M,M)-A(M)-S_0(M,M)/2$, the coefficient of $p_r$ is

$$
\frac{((-1)^r-1)(3h_1(r)+h_2(r))}{8}+64\,\mathbf1_{r=7}.
$$

It vanishes for even $r$ and equals $-3,5,-3,37$ for $r=1,3,5,7$,
respectively. Bounding these by $5+32\,\mathbf1_{r=7}$ gives

$$
f(M,M)-A(M)\le \tfrac12 S_0(M,M)+
\tfrac52(t^2-U)+\tfrac18 S_1(M,M).
$$

Hilbert–Schmidt Cauchy–Schwarz gives $S_0(M,M)\le U$. To finish (2),
we prove $S_1(M,M)\le8(t^2-U)$. Write
$M=\sum_i m_i|u_i\rangle\langle u_i|$ in an orthonormal eigenbasis. Then

$$
S_1(M,M)=\sum_{i,k} m_i m_k\sum_{E\in\mathcal E_1}
|\langle u_i|EJ|\overline{u_k}\rangle|^2.
$$

Terms with $i=k$ vanish since $EJ$ is skew-symmetric at weight one.
Partition the eight sites into four pairs. On any one pair, let $L$
be a complex linear combination of the six weight-one two-qubit Paulis
with coefficient vector of Euclidean norm one. It has Frobenius norm
$2$ and $L(Y\otimes Y)$ is skew-symmetric. A complex skew-symmetric
matrix $C$ satisfies $\|C\|_{\rm op}^2\le\|C\|_F^2/2$. Indeed, if
$Cv=s u$ and $C^\dagger u=s v$ are unit singular vectors for its
positive largest singular value, then $C\bar u=-s\bar v$ and
$\bar u\perp v$ by $v^TCv=0$. Hence $\|L\|_{\rm op}\le\sqrt2$.
Tensoring with identities preserves that bound. By duality of the
Euclidean norm, each pair contributes at most $2$ to the inner sum
for fixed $i,k$. Summing gives $8\sum_{i\ne k}m_i m_k=8(t^2-U)$
as an upper bound, proving (2).

## Splitting off the five largest eigenvalues

Write $\rho=H+M$ with $H$ the spectral part on the first five eigenvectors,
so $HM=0$. Retain $t,U$ for $M$ and set $a=t-1/16$,
$T=f(H,\rho)$ and $p=\operatorname{tr}\rho^2$. By (1),

$$
a=\sum_{i=1}^5(q-\lambda_i)\ge0,\quad
T=qa-\sum_{i=1}^5(q-\lambda_i)^2,\quad
qa-a^2\le T\le qa-a^2/5.
$$

The low-weight traces of $M$ and $H$ cancel, hence $A(M)=A(H)$.
For each weight-one or weight-two Pauli, Cauchy–Schwarz on the support
of $H$ gives
$(\operatorname{tr}HE)^2\le5\operatorname{tr}(HEHE)$
by applying it to $\sqrt H E\sqrt H$. Thus $A(M)\le5 f(H,H)$.
By (1), symmetry, positivity and (2),

$$
qt-U=f(M,H)+f(M,M)
\le 5T+\tfrac12U+\tfrac72(t^2-U). \tag{3}
$$

Since $p=q(1-t)-T+U$, the bounds $U\le t^2$ and (3) respectively give

$$
p\le P_1=q-T-qt+t^2,\qquad
p\le P_2=q+\tfrac32T-\tfrac32qt+\tfrac74t^2.
$$

At rank six $U=t^2$ and $t=\lambda_6$. Equation (3) implies
$qt-\tfrac32t^2\le5(qa-a^2/5)$, or
$256a^2+480a-3\ge0$. Its nonnegative root is
$b=(2\sqrt{57}-15)/16$, proving the claim about $\lambda_6$.

For arbitrary rank, use the following upper bounds for $p$, with
$t=1/16+a$ throughout.

| Interval of $a$ | Upper bound |
|---|---|
| $[0,b]$ | $P_2$ at $T=qa-a^2/5$ |
| $[b,1/64]$ | $(3P_1+2P_2)/5=q-6qt/5+13t^2/10$ |
| $[1/64,1/16]$ | $P_1$ at $T=qa-a^2$ |
| $[1/16,1]$ | $q-qt+(1-t)/80$ |

For the last row use $T\ge\lambda_5 a$, $U\le\lambda_5t$, and
$\lambda_5\le(1-t)/5$. Each bound is convex in $a$, so it suffices
to check its two endpoints. The two bounds meeting at $b$ both equal
$(203-25\sqrt{57})/80$ there. Every other endpoint is smaller.
This proves the stated purity bound.

## Robust obstruction to low-rank constructions

There is also a quantitative statement without exact uniformity. For any pure eight-party state of local dimension six and fixed splitting as above, write
$
 D=\sum_{|S|=4}\left(1296\operatorname{tr}\rho_{6,S}^2-1\right)
$
for the sum of the 70 normalized purity defects on the original sites. The qubit-layer marginal $\rho$ satisfies, for $1\le l\le 256$,
$
 \sum_{i=1}^l\lambda_i\le \frac{3l}{16}
    +\frac12\sqrt{l(1-l/256)D}.                                      \tag{4}
$
Indeed, let $\mathcal M$ be the Pauli map defined by
$\operatorname{tr} M\,\mathcal M(\rho)=\operatorname{tr}M\rho+f(M,\rho)$.
It dominates $\rho$ in positive order. The map has multipliers $24,24,8,8$ at weights $1,2,3,4$ respectively and zero above. Thus $R=\mathcal M(\rho)-3I/16$ is traceless and
$
 \operatorname{tr}R^2=\frac1{256}\sum_{j=1}^4 c_j^2 A_j(\rho)\le D/4
$
with the listed $c_j$. Indeed tracing out the four qutrits cannot increase normalized purity, by Hilbert–Schmidt Cauchy–Schwarz. Hence $D\ge\sum_{j=1}^4\binom{8-j}{4-j}A_j(\rho)$ after counting the quartets containing each support. For each $j$, $c_j^2\le64\binom{8-j}{4-j}$. For the top-$l$ projector $P_l$ use $\operatorname{tr}P_l R=\operatorname{tr}(P_l-lI/256)R$ and Cauchy–Schwarz to get (4).

In particular a Schmidt rank at most five across any such layer split forces $D\ge 4/1255$. This applies even after arbitrary local changes of the factorization and excludes shallow cross-layer preparation from product layers whenever the product of the cross-layer operator Schmidt ranks is at most five. Indeed each operator Schmidt term maps a product vector to another product vector. The dimension-six state is otherwise unrestricted.

## Background and verification

The proof uses [Rains' shadow enumerators](https://arxiv.org/abs/quant-ph/9611001)
and their [two-copy interpretation by Miller et al.](https://arxiv.org/abs/2408.16914).
The mixed-state purity question is studied by
[Kłobus et al.](https://arxiv.org/abs/1906.01311).
[Zhang et al., Example 3](https://arxiv.org/pdf/2408.15515#page=3)
construct an eight-qubit four-uniform mixed state of purity $1/8$.
The present bound leaves a gap to that example and makes no optimality claim.
The [cngilliland notes on eight-party layers and symmetries](https://gist.github.com/cngilliland/2faa41c6970a3632d4c4932558aac6e1)
provide related background on restricted constructions. The estimate here
uses the spectral split of an arbitrary four-uniform mixed state and bounds
its tail via (2), including when neither layer has a fixed Pauli check.

Run `python3 verify.py` with Python 3.9 or newer. The script checks the
Pauli multipliers, the two-copy coefficients, and the endpoint arithmetic
exactly. No optimization software or input data is needed.
