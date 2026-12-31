# PC-91649 · Eleven is the exact Bargmann test length in dimension six for every tuple size

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[What order of Bargmann invariants detects a missing common real basis when every pair passes?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091649/)

**Partial result**

I prove $L(6,n)=11$ for every $n\ge3$. Differentiating a simple spectral projection forces a single connecting edge between two three-dimensional spaces. The resulting matrix algebras exclude the last two-plane obstruction to the eleven-letter test.

This settles dimension six. The exact function in general dimension remains open. The proof uses the prior layer reduction, then treats all cases on the two three-dimensional sides, including reducible and multiple-eigenvalue cases.

## Result and prior input

I prove $L(6,n)=11$ for every $n\ge3$. This closes the first ambiguity in [Titov #16738](https://github.com/OpenRSI-Foundation/physics-commons/issues/16738). I use [Shen, Fei and Ma, Theorem 3 and Appendix C](https://arxiv.org/pdf/2612.46435) for the matching lower bound and their simple-spectrum upper bound in dimension three.

Let $V$ be the real span of the identity and the six-dimensional Hermitian inputs. Assume real traces through length 11. This extends by real linear expansion. The cost of a matrix is an upper bound on the length needed to express it as a real sum of words, including the empty word. Use these parts of [Titov's proof](https://github.com/DTitovAI/physics-commons-research/blob/ae0ca3732953359bdd70c96fe2994a183dda17e2/pc-91649/proof.md).

* By §§2–3 and 5–6, a counterexample is irreducible, $\dim V\ge4$, and admits a simple $T\in V$ with unit eigenvector $v$ such that the complex spans $F_j(v)$ of words through length $j$ on $v$ have successive increments $1,2,1,2$. The pairwise-real hypothesis enters the reduction in §2.
* The word Gram matrix is real since the projector onto $v$ costs five and $5+2\cdot3=11$. In a real orthonormalization adapted to the layers, every generator is real except possibly within the terminal two-plane. Nonconsecutive layers have zero coupling by Hermiticity. The columns from the preceding singleton $p$ into the terminal plane are real and span that plane. Some generator has nonzero imaginary part there.

Here and below singleton labels also denote unit vectors. We need the following cost tests at **other** unit vectors $z$. If $zz^\dagger$ costs $c$, words of lengths $r,s$ on $z$ have real inner product when $c+r+s\le11$. An inserted generator costs one more. Select a basis by increasing word lengths. Diagonal entries in that basis are automatically real. Each case below forces reality.

1. $c\le2$. The largest two lengths are at most five and four. The only case beyond budget has all layers singletons. Stop at the first five vectors, whose two largest lengths are four and three, then apply the leaf argument below.
2. $c\le3$ and $\dim F_2(z)\ge4$, or $c\le4$ and $\dim F_1(z)\ge3$. The height is at most four. At height four the last layer is a singleton. In the cost-four case at height four the sizes are $1,2,1,1,1$. The first five vectors are real for all compressed generators and the leaf argument applies. In the cost-three case even lengths four and three fit.
3. $c\le5$, $\dim F_1(z)\ge3$ and $\dim F_2(z)\ge5$. The two largest lengths sum to at most five.

The leaf argument is Titov §4. A real core with a final vertex coupled only to one basis vector is realifiable under the $2d-1$ tests when $\dim V\ge4$. Briefly, if two couplings have independent phases, take a nonscalar generator with zero coupling and subtract its leaf diagonal, obtaining a nonzero core operator $D$. From the attachment vector take a shortest word $W$ reaching $D$. The product $DW$ is real and supported in the core, since a leaf visit leaves too few steps. The trace against $W^\dagger D^2W$ detects the two phases with two more letters. If $|W|=4$ then $D$ has rank one by minimality in a core of size five, so replace $D^2$ by a scalar multiple of $D$ and the cost is eleven. Shorter lengths already fit.

## 1. Eigenvector variation gives a single connecting edge

Write $L=F_1(v)$, $C=L^\perp$, both of dimension three. In the terminal plane the imaginary part of $A\in V$ is $f(A)$ times the standard real skew matrix. Write $b_A$ for the column from $p$ into that plane. Thus $f\ne0$ and $b$ has rank two.

Choose a real unit $e\in L\ominus\mathbb C v$ with $Te\in L$, possible since there is only one row to $p$. Put $Tv=\lambda v$. Since the columns on $v$ are real and span $L$, choose $A\in V$ with $(I-vv^\dagger)Av=(\lambda I-T)e$. Along the simple eigenvector branch for $T+sA$ choose phase so its derivative at zero is $e$, by differentiation. Every length-six word $W$ has real expectation on that branch since each simple projector costs five. Thus
$$
\operatorname{Im}(\langle e,Wv\rangle+\langle v,We\rangle)=0 .
$$
For $W=H_1\cdots H_6$ take $H_4\in\ker f$ with $b_{H_4}\ne0$. The second summand has zero imaginary part. The shortest route from $v$ to the terminal plane, taking an imaginary step there, and returning to $e$ uses all six factors with the fourth from the left on the plane. The first summand has only the corresponding reverse route and its imaginary part is, up to sign,
$$
\langle e,H_1p\rangle\,\det(b_{H_2},b_{H_4})\,f(H_3)\,\langle p,H_5H_6 v\rangle .
$$
The last three factors can independently be made nonzero. Thus every generator has zero coupling from $e$ to $p$.

Let $t$ complete the real basis $v,e,t$ of $L$. The only coupling between $L,C$ is on the edge $t,p$. Let $U\subset V$ be the kernel of that coupling. A length-five word $W_0$ has imaginary part compressed to $L$ a nonzero real multiple of $tt^t$. Take the route from $t$ across $p$, using independent terminal columns with nonzero $f$ between them, then back. For every real combination $D$ of words in $U$ of cost at most six,
$$
D_C=0 \quad\Longrightarrow\quad t^tD_L t=0, \tag{1}
$$
by the trace of $D W_0$, subscripts denoting diagonal compressions. The original $T$ cannot belong to $U$, since then its simple spectral projectors in $L$ violate (1). Thus $V=U+\mathbb RT$, and $Uv$ spans $L$ since $Tv=\lambda v$. Rescale $T$ to write
$$
 T=\begin{pmatrix}A&tp^\dagger\\pt^t&B\end{pmatrix}
$$
with $A$ real symmetric. A necessary obstruction is
$$
 \operatorname{Im}\langle p,H_C J_C K_C p\rangle\ne0
 \quad\text{for some } H,J,K\in V, \tag{2}
$$
directly by the independent columns and $f$. Expectations on $p$ of two-letter compressed words are real.

## 2. Noncommuting restrictions on $C$

All traces on $C$ of words in $U_C$ through length eleven are real by subtraction of the real $L$ block. The same holds with one insertion of $B$. For every $U$-word $D$ with $|D|\le9$,
$$
 0=\operatorname{Im}\{\operatorname{tr}(B^2D_C)+p^\dagger D_Cp\}, \tag{3}
$$
using the trace of $T^2D$.

First suppose $U_C$ is irreducible. It has a simple pencil in size three. Indeed if a nonscalar member has a double eigenvalue and no perturbation splits it, every compression to the double plane is scalar by first-order splitting. A nonzero coupling to the third line then splits it by diagonalizing the coupled two-by-two block, while the orthogonal direction in the plane keeps the scalar eigenvalue. The absence of coupling contradicts irreducibility. The simple-spectrum bound of Shen–Fei–Ma makes $U_C$ real. Its words through length four span all real matrix units, by using the simple eigenprojectors of cost two and cyclicity at each eigenvector with at most two further letters. The single-insertion traces make $B$ real. Then (3) makes $pp^\dagger$ real as well, contradicting (2).

Next suppose $U_C$ is noncommuting but reducible. Its blocks are an irreducible plane and a character (one-dimensional representation). In the plane real traces of triples force the Pauli vectors into a common plane through zero by their scalar triple products. Make this block real. Single-insertion traces against a nonzero commutator force $B$ real on the plane. In (3) take $D$ to be that commutator. Its expectation on $p$ is real by the two-letter property. Thus the entries coupling the plane to the character in $B$ have a common phase up to sign, since the only possible imaginary part of the plane compression of $B^2$ comes from their outer product. Rephase the character so $B$ is real throughout.

The commutator test on $p$ lets us write $p=(r x,\zeta)$ with $x$ a real unit vector in the plane, $r>0$, and $\operatorname{Im}\zeta\ne0$. Otherwise (2) fails. The coupling of $B$ to the character is nonzero, also by (2). Write $D_C=D_2\oplus d$ for $D\in U$. Reality of $\langle p,D_C Bp\rangle$ says that the coupling is orthogonal to every $(D_2-dI)x$. The matrices $D_2-dI$ span a space of dimension at least two by noncommutation, so they cannot all annihilate $x$. In fact the coupling is **parallel** to $x$. Take a plane commutator $D$ as above in $\operatorname{tr}(T^3 D)$. The only imaginary part comes from the plane block of $Bp p^\dagger+p p^\dagger B$, since $B$ is real and the plane block of $pp^\dagger$ is real. This gives the assertion by $\operatorname{Im}\zeta\ne0$.

Write $w$ for the other plane direction. The matrices $D_2-dI$ therefore span all symmetric matrices with zero $xx$ entry. Subtracting scalar identities gives the projection onto $w$ and the exchange of $w,x$, both zero on the character. In particular the real algebra on $C$ is $M_2(\mathbb R)\oplus\mathbb R$, spanned at length two.

### Matching the representations

By (1) applied to $D^\dagger D$, every relation of length at most three on $C$ kills $t$ on $L$. Thus the map $D_C\mapsto D_Lt$ defined using representatives of length at most two intertwines the algebra action. Indeed multiply by one generator and reduce to length two. The difference is a relation of length at most three. The image is the cyclic space of $t$. Its dimension is at least two because a common eigenvector $t$ orthogonal to $v$ contradicts spanning by $Uv$. Hence it contains one copy of the plane, since the character occurs only once in the regular module. These subspaces are orthogonal and the identification can be made isometric by the matrix units.

For symmetric word combinations $D,E$ on $U$ of cost at most two, expand the trace of $T^2 D T E$. The two-crossing terms give
$$
0=\operatorname{Im}\{p^\dagger D_C B E_C p+
(t^tD_Lt)p^\dagger E_C Bp+(t^t E_L t)p^\dagger B D_Cp\}.
$$
For $D_C$ the $ww$ projector and $E_C$ the $xx$ projector the first and last terms vanish. The second has nonzero imaginary coefficient $r B_{x,{\rm char}}\operatorname{Im}\zeta$. Thus $t$ has zero $w$ component and a nonzero $x$ component.

The last line in $L$ must have the same character as in $C$. Otherwise $t$ lies entirely on the plane, so choose $t=x$ on $L$. Some word combination of length at most three vanishes on $C$ and is nonzero on the extra line. If none existed, reduction to length two would give a unital character of $M_2(\mathbb R)\oplus\mathbb R$ there, necessarily the original character. This isolates the extra line at cost three. Subtracting its action from a lift of the character projector then isolates the character vector $z$ on $C$ at cost three too. In the pair of $x$ coordinates ordered $L,C$, the outgoing part of $Tz$ is $u=(\overline\zeta,B_{x,{\rm char}})^t$. It has no other outgoing component. The exchange gives a vector on the $w$ coordinates at length two, after removing the $z$ component. Also $T^2z$ contributes the image of $u$ by the real symmetric $xx$ block of $T$, modulo $u$ on those coordinates. This block has off-diagonal entry $r\ne0$, so $u$ with nonreal ratio is not an eigenvector. Thus $\dim F_2(z)\ge4$, impossible.

### Two matched copies

Order coordinates by $w,x,$ character, with two entries per group in order $L,C$. Every generator in $U$ acts identically on the two copies. Use $E_{ij}$ for matrix units on $w,x$ tensored with the identity on copies. Each costs at most two. Write
$$
T=\begin{pmatrix}
D&F&Y^\dagger\\ F&X&Z^\dagger\\Y&Z&G
\end{pmatrix},
\quad Y=\operatorname{diag}(g,0),\qquad
Z=\begin{pmatrix}a&t_{\rm char} r\\
\overline\zeta t_x&B_{x,{\rm char}}\end{pmatrix}.
$$
Here $D,F$ are real diagonal, $X$ real symmetric with off-diagonal $r t_x\ne0$, and $a,g$ real. Set $N=(T^2)_{xx}$. Its off-diagonal has nonzero imaginary part from $Z^\dagger Z$. Both $D$ and $F$ must be scalar. Indeed the traces of $XND$ and $XNF$ are real by inserting three matrix units between $T,T^2,T$ in the full trace, selecting the required blocks. The cost is at most ten. For example $\operatorname{tr}(E_{wx}T E_{xx}T^2 E_{xw}T)=\operatorname{tr}(XND)$. For a diagonal matrix the imaginary part is a nonzero constant times the difference of its entries.

If $g\ne0$, take a real unit eigenvector $u$ of $X$. Both components are nonzero. Its projector in the $x$ group costs five by $E_{xx}T E_{xx}$ and the distinct eigenvalues. From this root the first span contains $u$ in both the $w$ and $x$ groups and $Zu$ in the character group. At the next step $Yu$ adds a second independent character vector since $(Zu)_2$ has nonzero imaginary part. Acting on $Zu$ by $T$ adds a fifth dimension, since the $x$ component $Z^\dagger Z u$ is not collinear with $u$ by the nonzero imaginary skew part. This contradicts cost test 3.

If $g=0$ and $Z$ is singular, choose a basis of the two copies making $X,Z^\dagger Z$ real (two Hermitian matrices of size two have this property by diagonalization and rephasing). Apply it in both the $w,x$ groups. For rank one the real Gram matrix permits writing $Z$ as a unit output vector times a real row. Use that unit vector first in the character basis and rephase the second vector to make $G$ real. Rank zero is immediate. All generators are then real.

Finally suppose $g=0$ and $Z$ invertible. The restriction of $U$ to $C$ is faithful by the matching just proved, so $V$ modulo the identity is spanned by $T$, the $w$ projector and the exchange. Select two **original** inputs with independent projections on the $T$ and exchange coordinates. Their real span with the identity contains a matrix $J$ equal to the exchange plus a multiple of the $w$ projector, and a matrix $H=T$ plus a multiple of that projector. Their common conjugation preserves the kernel of $J$, the character group, and the range of $H$ from there projected onto its complement, the entire $x$ group by invertibility. It therefore preserves the $w$ group too. It commutes with the $w$ projector and hence with all of $V$. The fixed real basis contradicts the assumed obstruction.

## 3. Commuting restrictions on $C$

Now suppose $U_C$ commutes. For any commutator $D$ of two members of $U$, (1) applied to $(DH)^\dagger DH$ for $H\in U$ makes $D_L$ vanish on $Ut$. This has dimension at least two since $t$ cannot be a common eigenvector. A real skew matrix of size three has even rank, so $D_L=0$. Diagonalize $U$ separately on both sides, using a real basis on $L$.

As $Uv$ spans $L$, its three characters are affinely independent. At least two of them see $t$, and each that does also occurs on $C$, by (1) with the corresponding joint projection. This projection costs at most five by univariate interpolation in a generic member. Hence at most four distinct characters occur. If four occur there is a singleton, whose projector costs at most two. Indeed among the other three points one can find two whose line misses the singleton, since the full set is not collinear. Multiply a linear affine function vanishing on those two by one vanishing on the third and normalize. The same singleton argument holds for three distinct points. Cost test 1 now leaves just three characters, each doubled, one occurrence on each side. Their joint projections $P_i$ have cost one.

Rephase the three coordinates of $C$ so $p$ is real. It has at least two nonzero entries by the rank-two condition on terminal columns, since the only extra generator is $T$. By reality of all two-letter expectations on $p$, $Bp$ is real at the supported coordinates. If one coordinate of $p$ vanishes, choose its phase so $Bp$ is real there as well. By (2) the imaginary part of $B$ is a nonzero real skew matrix. It annihilates $p$, hence is a nonzero multiple of the cross-product matrix for $p$. In particular the original real structure on $L$ has been kept and the only nonreal entries in $T$ are in $B$.

### Full support of $p$

Take $i$ with $t_i\ne0$. On the $i$th pair $T_{ii}=P_i T P_i|_{\operatorname{ran}P_i}$ is real symmetric with nonzero off-diagonal $t_i p_i$. Each of its two real normalized eigenvectors $z$ has both entries nonzero and a projector of cost three. At each other pair $j$, $T_{ji}z$ is nonzero by the nonzero imaginary part of $B_{ji}$. Thus $F_2(z)$ contains $z$ and the two projected outgoing vectors. Test 2 forces equality with their span. In particular $(T^2)_{ji}z$ is a real multiple of $T_{ji}z$ (reality follows by taking the inner product of $P_jTz$ and $T^2z$). For both eigenvectors together this says
$$
(T^2)_{ji}=T_{ji} S,\qquad S=\alpha I+\beta T_{ii}
$$
with real coefficients depending on $i,j$. The only nonreal entry of $T_{ji}$ is the bottom right one. The bottom left of $(T^2)_{ji}$ is real since $Bp$ is real, forcing $S$ diagonal and hence scalar. It follows that $\operatorname{Im}(\overline{B_{ji}}(B^2)_{ji})=0$. Thus the product around the triangle in $B$ is real.

But for distinct $i,j,k$ the imaginary part of $\operatorname{tr}(P_i T P_j T P_k T)$ is the imaginary part of that triangle plus the three terms using the connecting edge twice. These terms are
$$
t_i^2 p_j p_k\operatorname{Im}B_{jk}+
t_j^2 p_k p_i\operatorname{Im}B_{ki}+
t_k^2 p_i p_j\operatorname{Im}B_{ij}.
$$
By the cross-product formula their sum is a nonzero signed multiple of $p_i p_j p_k$, since $\|t\|=1$. This contradicts reality.

### Two supported coordinates

Let $p_i=0$ and $p_jp_k\ne0$. The same triangle trace gives a real triangle product since the three extra terms vanish. Put $d=Bp$ real. Then $d_i\ne0$, since otherwise the columns projected off $p$ from all $U_C p$ and $Bp$ would span at most one dimension. Now
$$
\operatorname{Im}\operatorname{tr}(P_i T P_j T^3)
=(1-t_i^2)p_j d_i\operatorname{Im}B_{ij}.
$$
Indeed the purely $B$ term has zero imaginary part by Cayley–Hamilton and the real triangle product. The $CC$ block of $T^3$ adds $Bp p^t+p p^t B+(t^t A t)pp^t$ to $B^3$. This contributes $p_j d_i\operatorname{Im}B_{ij}$. The other nonreal term is $t_i^2p_j\operatorname{Im}(B^2p)_j=-t_i^2p_jd_i\operatorname{Im}B_{ij}$. All other terms are real because $p_i=0$ and $Bp$ is real. The displayed quantity cannot vanish, since $t$ has at least two supported coordinates and $\operatorname{Im} B_{ij}$ is a nonzero multiple of $p_k$.

This exhausts the two-block possibilities. Thus the eleven-letter trace test suffices, proving the asserted equality.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091649/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16459)

[Shen, Fei and Ma](https://arxiv.org/pdf/2612.46435), Theorems 1 and 3, Appendices A and C. [Titov, pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/ae0ca3732953359bdd70c96fe2994a183dda17e2/pc-91649/proof.md), §§2–6. The question was proposed in [#16459](https://github.com/OpenRSI-Foundation/physics-commons/issues/16459).

## Prior work on this problem

[Titov #16738](https://github.com/OpenRSI-Foundation/physics-commons/issues/16738) gives the exact answers through dimension five and a necessary layer pattern in dimension six. I use that reduction and its leaf argument. The new result rules out the pattern as an obstruction in dimension six.
