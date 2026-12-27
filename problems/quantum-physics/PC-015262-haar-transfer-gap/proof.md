# A uniform spectral gap for Haar impurities in boundary chaos

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result for PC-015262

Fix the same two-site gate at all collisions and all widths. Write $W=U^\dagger$, with the register first and the moving ancilla second. Define a one-site linear map on traceless matrices by
$$
 L(X)=\frac1q\operatorname{Tr}_{\rm register}
              [W(X\otimes I)W^\dagger],\qquad
 s=\sigma_{\min}(L)
$$
in the Hilbert–Schmidt norm. For the channel and the traceless spectral radius in [PC-015262](https://openrsi.foundation/openrsi-physics/commons/p/PC-015262/), at every width $\tau\ge1$,
$$
 r_\tau\le\sqrt{1-s^2}.
 \tag{1}
$$
In particular for Haar $U\in\mathrm U(q^2)$ and every fixed $q\ge2$, almost surely
$$
 \inf_{\tau\ge1}(1-r_\tau)\ \ge\ 1-\sqrt{1-s^2}\ >0.
$$

This answers the uniform-gap question for Haar impurities, including $q=2,3,4$. The previous almost-sure [bound by Feng-Yuan Kuang, #6771](https://github.com/OpenRSI-Foundation/physics-commons/issues/6771) for Haar gates decays as $\exp[-C\tau^2 q^{2\tau}\log(2\tau)]$. The proof below uses the ordered collisions to locate a loss of norm before the size of the register chain enters. We also give a local test admitting singular $L$ and an explicit such family. The eventual constancy question stays open. For the specified T-dual ensemble $L=0$, so these tests leave its limiting gap open as well.

## 1. The first traceless register

View a single-site matrix space as a Hilbert space $\mathcal H$ with inner product $\operatorname{Tr}(X^\dagger Y)/q$. Set $e=I$ and $K=e^\perp$. Let $\mathcal W$ be conjugation by $W$, a unitary on $\mathcal H\otimes\mathcal H$. In these coordinates the channel $T_\tau$ adjoins $e$ at the ancilla, performs the successive $\mathcal W$ interactions in register order $1,\ldots,\tau$, and contracts the final ancilla against $e$. The last operation supplies the $1/q$ factor of the physical maximally mixed state.

The full traceless space is the orthogonal sum
$$
 \bigoplus_{j=1}^\tau E_j,\qquad
 E_j=e^{\otimes(j-1)}\otimes K\otimes\mathcal H^{\otimes(\tau-j)}.
$$
For an input in $E_j$, the first $j-1$ collisions fix the register and ancilla identities. The output still has that identity prefix and has zero overall trace by trace preservation. Therefore $T_\tau E_j\subseteq\bigoplus_{i\ge j}E_i$. The eigenvalues on the traceless space, with algebraic multiplicities, are those of the diagonal blocks
$$
 B_j=P_{E_j}T_\tau|_{E_j}.
$$
This assertion only uses triangularity and allows large Jordan blocks.

At collision $j$ the local isometry $x\mapsto\mathcal W(x\otimes e)$, on $x\in K$, splits as
$$
 \mathcal W(x\otimes e)=e\otimes Lx+Vx,\qquad Vx\in K\otimes\mathcal H.
$$
In particular $V^\dagger V=I_K-L^\dagger L$. The register at $j$ is never touched again during this sweep. Thus its final projection onto $K$ can be applied **immediately** after this collision, selecting exactly $V$. If $D=\mathcal H^{\otimes(\tau-j)}$ is the suffix, then up to the fixed prefix
$$
 B_j=(I_K\otimes C_j)(V\otimes I_D)
 \tag{2}
$$
for a contraction $C_j:\mathcal H\otimes D\to D$ given by the remaining collisions and the ancilla contraction. This works also for an empty suffix. It follows that $\|B_j\|\le\|V\|=\sqrt{1-s^2}$, proving (1). The full traceless channel need not have this one-step norm bound. For instance at a swap it can shift a traceless operator to another site without loss even though its spectral radius vanishes.

## 2. The Haar conclusion

In any fixed orthonormal basis of $K$, the entries of $L$ are polynomials in the entries of $U$ and their conjugates. At a swap, $L$ identifies the two copies of $K$ isometrically. Therefore $|\det L|^2$ is a real analytic function on the connected unitary group which is nonzero somewhere. Its zero set is Haar-null, by the real analytic zero-set theorem in charts and smoothness of Haar volume. Hence $s>0$ almost surely. There is a single exceptional null set independent of $\tau$.

For comparison, for the T-dual gates in the question, up to local unitaries the interaction is $\sum_a|a\rangle\langle a|\otimes D_a$ for unitary $D_a$. Tracing the register in the definition of $L$ gives $\sum_a X_{aa}D_aD_a^\dagger/q=0$ for traceless $X$. The local unitaries preserve that conclusion.

## 3. A stronger finite test for singular leakage maps

For $M$ an operator on $K$ define $\Phi(M)=V^\dagger(M\otimes I_{\mathcal H})V$ and $M_m=\Phi^m(I_K)$. Then
$$
 r_\tau\le \|M_m\|^{1/(2m)}\quad(m\ge1,\ \tau\ge1).
 \tag{3}
$$
Indeed for positive $M$, (2) implies
$$
 B_j^\dagger(M\otimes I_D)B_j\preceq \Phi(M)\otimes I_D.
$$
Iterating gives $(B_j^m)^\dagger B_j^m\preceq M_m\otimes I_D$, proving (3). Each $M_m$ is a positive contraction. For T-dual gates $\Phi(I_K)=I_K$, so (3) likewise gives only the bound one.

To decide whether **any** $m$ gives a strict inequality, it suffices to test $m=q^2-1$. Write $Vx=\sum_i V_i x\otimes e_i$ for an orthonormal basis of the ancilla matrix space. Then $F_m=\ker(I_K-M_m)$ satisfies
$$
 F_0=K,\qquad
 F_{m+1}=\ker L\cap\bigcap_i V_i^{-1} F_m
$$
where the superscript denotes a preimage. This follows by writing $I_K-M_{m+1}=L^\dagger L+\sum_i V_i^\dagger(I_K-M_m)V_i$. The subspaces decrease and once they repeat they stabilize. Their limit is the largest common invariant subspace of the $V_i$ inside $\ker L$. If it is zero, a uniform gap follows in at most $\dim K$ tests. Existence of a nonzero subspace only signals a limitation of this sufficient criterion.

### Example

For Pauli matrices $X,Y,Z$, let $W=\exp(i a X\otimes X)\exp(i b Y\otimes Y)$ and write $s_a=\sin(2a)$, $s_b=\sin(2b)$ and analogously $c_a,c_b$ for cosines. Direct Pauli conjugation gives
$$
 X\otimes I\mapsto c_b X\otimes I+s_b Z\otimes Y,\qquad
 Y\otimes I\mapsto c_a Y\otimes I-s_a Z\otimes X.
$$
For $Z\otimes I$ the four output coefficients on $Z\otimes I$, $I\otimes Z$, $Y\otimes X$, $X\otimes Y$ are $c_a c_b$, $s_a s_b$, $s_a c_b$, $-c_a s_b$. Thus $L$ has rank one when $s_as_b\ne0$. Put $h=s_a^2s_b^2$. Then $I-M_1=h|Z\rangle\langle Z|$ in operator Hilbert space, and
$$
 I-M_2=h\operatorname{diag}(s_b^2,s_a^2,1+c_a^2 c_b^2)
$$
because the three first-site $Z$ components have orthogonal ancilla labels. Consequently
$$
 r_\tau\le(1-h\min(s_a^2,s_b^2))^{1/4}<1
$$
whenever $s_as_b\ne0$. At $a=b=\pi/4$ this gives $r_\tau=0$ for every $\tau$.

## 4. A sharper estimate using both ends

Write $M_m'$ and $s'$ for the local tests above with $W^\dagger$ in place of $W$. Then
$$
 r_\tau\le
 \max\left\{r_1,(\|M_m\|\|M_m'\|)^{1/(2m)}\right\}.
 \tag{4}
$$
In particular the second entry for $m=1$ is $\sqrt{(1-s^2)(1-(s')^2)}$. If $r_t$ at any finite width $t$ reaches or exceeds the second entry for some $m$, then $r_\tau=r_t$ for every $\tau\ge t$.

To prove this, refine $E_j$ according to the last traceless site $k$. Denote the resulting spaces by $E_{jk}$ for $1\le j\le k\le\tau$. For $j<k$ the middle positions are arbitrary, the two ends are in $K$ and the exterior positions are identities. For $j=k$ just that site is in $K$. The adjoint of the channel is the reverse sweep with $W^\dagger$ and therefore preserves identity suffixes. Thus a component ending at $k$ cannot map to one ending before $k$, by taking the adjoint against the space with identity from $k$ onward. Together with the prefix argument this makes the matrix triangular in order of increasing interval length.

For its diagonal block $B_{jk}$ one can discard all exterior sites. The input prefix acts trivially and the projection on identity at the suffix, combined with the final contraction against the identity ancilla, propagates backwards unchanged. Consequently the singleton diagonal blocks are precisely the one-site traceless channel. The others depend only on length, which also proves spectral nesting as the width increases.

Take $j<k$ and $m$ sweeps with distinct ancilla wires. In each sweep of $B_{jk}$ the first endpoint collision is $V$, the last is $(V')^\dagger$ for the reverse gate's isometry component $V'$, and the intervening collisions are unitary. This follows by moving the first endpoint output projection and the last endpoint input projection against their respective collisions. Across different sweeps the left endpoint operations commute past all interior and right operations of other sweeps, since they act on disjoint wires. Likewise the right operations commute past the interior operations of other sweeps. Hence in $B_{jk}^m$ the $m$ first endpoint maps can all be performed first, followed by the unitary interior circuit and then all last endpoint maps. The stack of first maps has squared norm $\|M_m\|$, since contracting its adjoint against it yields precisely $m$ applications of $\Phi$ to $I_K$. Taking the adjoint of the last stack gives the same statement with $M_m'$ in reverse sweep order. This proves (4).

## 5. Exact stabilization for a deterministic family

Let $F$ be swap and $W=c I+i b F$ with $c=\cos\theta$ and $b=\sin\theta$. For all $q\ge2$,
$$
 r_1=c^2,\qquad r_\tau=1-b^4\quad(\tau\ge2).
$$
Thus (4) can be sharp at width two even when $r_1$ is strictly smaller. This family has Haar measure zero.

Indeed the two one-site marginals of $\mathcal W(x\otimes I)$ for $x$ traceless are $c^2x$ on the register and $b^2x$ on the ancilla. The commutator with swap has zero partial traces, as follows by expanding the swap in matrix units. Hence $s=s'=b^2$ and (4) gives the upper bound. At two sites put $A=F_{12}-I/q$, a nonzero element of $K\otimes K$, and label the ancilla $a$. In the first collision the projected image of $A\otimes I_a$ is
$$
 c^2 A\otimes I_a+i b c [F_{1a},F_{12}].
$$
Here the term $b^2(F_{2a}-I/q)$ is removed by projection on $K$ at site 1 and the commutator already has zero partial trace there. The reverse collision at site 2 projected on $K$ at that site gives
$$
 c^2 A\otimes I_a-i b c [F_{2a},F_{12}],
$$
the same vector because $F_{12}$ commutes with $F_{1a}+F_{2a}$. For two sites there is no interior operation. With tensor identities on the other endpoint implicit, $B_{12}=(V')^\dagger V$ and $VA=V'A$. It follows that $B_{12}A=(V')^\dagger V'A=(1-b^4)A$. Spectral nesting gives the result for every larger width.
