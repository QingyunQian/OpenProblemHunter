# Monomial unitaries between arbitrary stabilizer codes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We allow a nonlinear permutation of all computational basis strings and arbitrary phases. Neither code needs to be CSS. The proof uses a version of [three-input transfer](transfer.md) with a quotient of **output** bits as an extra coefficient group. This makes it possible to remove the permutation of each commutator by a product of local output stabilizers before transferring its scalar phase. There is no assumption on the generation of the pure-Z subgroup of either code.

## Statement

Use the finite metric cell complex $X$, exceptional vertices $B$, ball subcomplex convention and qubit positions of [the transfer lemma](transfer.md). Let $\mathcal Q$ be a qubit stabilizer code of distance $d$ with a generating list of stabilizers supported on balls of radius $r$. Let $U$ map $\mathcal Q$ onto a stabilizer code $\mathcal Q'$ on the same sites. Assume
$$
 U|t\rangle=e^{2\pi\mathrm i u(t)}|\pi(t)\rangle
$$
for a permutation $\pi$ and phases $u(t)\in\mathbf R/\mathbf Z$. Suppose both conjugations by $U$ and by $U^\dagger$ take operators supported on any set into its radius-$s$ neighborhood. A finite-depth bounded-range circuit has this property, with $s$ at most the sum of the per-layer gate diameter bounds. The monomial condition concerns the final unitary only.

Put $\rho=r+s$, choose $R_0>\rho+10s$, and use $R_j=3^jR_0$ through $j=9$. Assume that at every center outside $B$, the balls of radii $R_0,\ldots,R_8$ have zero reduced integral homology in degrees zero, one and two. Assume that each ball of radius $R_9+s$ and, separately, the entire $(2R_9+s)$-neighborhood of $B$ carry fewer than $d$ qubits. These are convenient sufficient scales.

**Theorem.** The induced isomorphism of the two codes takes the logical Pauli group to the logical Pauli group under conjugation. Thus it is Clifford in stabilizer coordinates and agrees on $\mathcal Q$, up to phase, with a possibly nonlocal physical Clifford.

The hypotheses for fixed $r,s$ hold eventually on the bounded-degree left-right Cayley families of [the examples](cayley.md) with linear distance and bounded qubit multiplicity. The proof also allows single-qubit Clifford changes of coordinates independently before and after the monomial unitary, since they preserve the support, distance and stabilizer hypotheses.

## 1. Input and output Pauli labels

Use unsigned binary Pauli labels, with two bits at the position of each qubit. Let $A_1$ be the stabilizer space of $\mathcal Q$, and let $C_1$ be its symplectic orthogonal, the Pauli centralizer. Use $A_2=A_3$ and $C_2=C_3$ for the analogous output spaces. Each $A_i$ has generators supported in balls of radius $\rho$.

For the output assertion, take all output stabilizers supported inside the radius-$\rho$ balls about the input check centers. For each input generator $g$, $UgU^\dagger$ is a local unitary on such a ball and fixes $\mathcal Q'$ pointwise. The reduced normalized code projector on that ball is proportional to the projector onto the joint positive eigenspace of all output stabilizers supported there. This follows by tracing the stabilizer expansion. The local unitary fixes this eigenspace pointwise, since the latter is spanned by partial inner products of code vectors with vectors on the complement. Thus the listed local output stabilizers imply every constraint $UgU^\dagger$. Their joint space is exactly $\mathcal Q'$, so they generate its stabilizer by the stabilizer dimension formula.

On any radius-$R_9$ ball, and on the union of radius-$2R_9$ balls about $B$, each pair satisfies
$$
                           A_i|_J=C_i|_J,                         \tag{1}
$$
where $J$ denotes the corresponding qubits with both bits. Indeed every operator on the region acts as a scalar after compression to the input code by distance. The same holds for the output code by pulling an operator back through $U$ and using the enlarged size bounds. A Pauli supported there that commutes with the stabilizer therefore acts as a scalar and belongs to the stabilizer up to phase. Taking symplectic annihilators on the region gives (1). In particular logical labels can be chosen zero on the entire indicated exceptional neighborhood.

For a label $w=(w_X,w_Z)$ write $P_w=X^{w_X}Z^{w_Z}$. Consider
$$
 V_x=UP_xU^\dagger,\qquad
 W(x,y,z)=[[V_x,P_y],P_z],\qquad [L,M]=LML^\dagger M^\dagger .      \tag{2}
$$
For $x\in C_1,y\in C_2,z\in C_3$, this preserves $\mathcal Q'$. It fixes that code pointwise if **any** one argument belongs to its $A_i$. In fact replacing any argument by its sum with a stabilizer label leaves the action of $W$ on the code unchanged, since the resulting scalar on the relevant Pauli cancels. Setting a label to zero gives the physical identity.

## 2. Local dependence and local changes

Fix any string $t$ with nonzero projection onto $\mathcal Q'$. Write
$$
       W(x,y,z)|t\rangle=e^{2\pi\mathrm i h(x,y,z)}
                            |t+b(x,y,z)\rangle .                  \tag{3}
$$
The string $t$ will remain fixed while transferring all three inputs. We use the following support facts.

* Each output bit of $b$ reads the labels only within radius $8s$ of that bit.
* The phase $h$ is a sum of functions reading the three labels in balls of radius $10s$. Each term may be taken zero when any of its three local arguments is zero.
* Changing one argument by one generator centered at $p$ gives $W'$ with $W'W^\dagger$ supported on the ball of radius $\rho+8s$ about $p$.

To check the radii, expand $W$ in the order
$$
 V_x P_y V_x^\dagger P_y^\dagger P_z
 P_y V_x P_y^\dagger V_x^\dagger P_z^\dagger .
$$
There are eight occurrences in total of $U$ or $U^\dagger$. The output bit $\pi(t)_j$ is local within $s$ by $U^\dagger Z_jU$, and the inverse permutation satisfies the same bound. Pauli factors act sitewise. Tracing bit dependencies through the word proves the first assertion. For the third, replace the changed Pauli occurrences one at a time. Each relative change is the new factor times the old inverse conjugated by a prefix, so its radius is at most $\rho+8s$.

For the second assertion observe that $u(t+e_j)-u(t)$ depends only on $t$ within $2s$ of $j$. Indeed this is the phase of $UX_jU^\dagger$ on $|\pi(t)\rangle$. The operator is supported within $s$ of $j$ and the bits supplied there read inputs within another $s$. Telescoping along any fixed site ordering from the zero string gives $u$ as a constant plus a sum of functions reading balls of radius $2s$. Apply the same argument to $U^\dagger$. Summing through the word, including the sitewise Pauli phases, gives the stated $10s$ bound. To normalize every term, apply to it the product of the three commuting operators that subtract the value with one slot set to zero. Their product preserves the sum $h$ because (2) is the identity when any slot is zero. The bit functions in the first assertion are already normalized.

We also need a fact about a local monomial unitary $K$ supported on a set $J$ that fixes $\mathcal Q'$ pointwise. At every supported string $t'$ its displacement is the flip of an output stabilizer **supported on $J$**. In fact $K$ fixes the range of the reduced code projector on $J$ pointwise, as in Section 1. Write $a=t'|_J$, and let $a'$ be the local output string. If $P_J$ projects onto that range, then $P_J K=P_J$ on the local Hilbert space, so $P_J|a'\rangle$ is proportional to $P_J|a\rangle\ne0$. Thus $\langle a'|P_J|a\rangle\ne0$. The local stabilizer expansion now gives the required Pauli.

In the third support assertion, $K=W'W^\dagger$ fixes $\mathcal Q'$ pointwise by (2). The string $t+b$ is supported because $W$ is monomial and preserves the code. It follows that **the change of $b$ under any single row toggle is the flip of an output stabilizer supported inside the radius-$(\rho+8s)$ ball about that row**. This statement is valid for arbitrary values of the other two centralizer labels.

## 3. A simultaneous lifting argument

We prove that for labels vanishing on the exceptional neighborhood in (1), $b$ is a sum of flips of local output stabilizers, chosen by local functions of the three labels. A global existence assertion about the sum alone would not control the phase in Section 4.

Use the center cellular chains and the groups $F_i(P),U_i(P)$ from [the transfer lemma](transfer.md), for the three respective pairs $A_i\subseteq C_i$ with radius $\rho$ in place of $r$. Here use $\mathbf F_2$ in place of $\mathbf Z$ throughout Section 3. Thus $F_i$ consists of binary functions of the available generator bits, zero at zero, and $U_i$ is its subspace of functions of the corresponding local physical pattern on $J_-(P)$. A qubit in $J_-(P)$ has its entire radius-$\rho$ ball in $P$. Pullback from physical patterns to row assignments is injective. At scale $R$ each cell $\sigma$ uses $P=P_R(\sigma)$, the intersection of radius-$R$ balls about its vertices.

Include a fourth coefficient space
$$
 E(P)=\mathbf F_2^{\{\text{qubits in }P\}},\qquad
 D(P)=E(P)/\{\text{flips of output stabilizers supported in }P\}.
$$
Maps on $E$ extend by zero and those on $D$ are induced. We do not assume injectivity on $D$. Use $UUUD$ for the tensor product in the displayed slot order, and $T_I$ for the result of replacing $U_i$ by $F_i$ for $i\in I\subseteq\{1,2,3\}$. All these embed cellwise into $T_{123}$ at the same scale. A zero-chain $a$ in $T_\varnothing$ at scale $R_0$ is given by the individual bits of $b$ at their qubit centers, reduced modulo $D$'s defining relations. This is permitted by the first radius bound and (1).

For $0\le j\le3$ put $L_j=(3^j-1)R_0$. Equalities up to error at step $j$ are taken away from cells all of whose vertices are within distance $L_j$ of $B$. Boundaries preserve errors. When a factor $F_i$ is present, the one- and two-chain assertions of Section 3 of [the transfer lemma](transfer.md) apply unchanged with the extra $D$ factor. For clarity, expand that $F_i$ in nonempty row monomials. A fixed monomial with a chosen row centered at $p$ is supported on cells in the radius-$R_j$ ball about $p$. Discard its component as error at step $j+1$ if $p$ is within $L_j+R_j$ of $B$. Otherwise freeze all coefficients on the common set $P=B_{2R_j}(p)$. A cycle up to error becomes an actual cycle with constant coefficients on the ball about $p$. A one-cycle fills there and a two-cycle is zero there. The coefficients on $P$ then map to all the cells of that ball at radius $3R_j$. This explanation uses functoriality alone on $D$.

**Three separate one-chains.** For each $i$ the image of $a$ in $T_i$ bounds a one-chain $b_i$ at step 1 up to error. To see the zero-chain assertion with only one free factor, use the same expansion in the $i$th slot and the same anchor $p$ as above with $j=0$. For each retained monomial its sum of coefficients on $P=B_{2R_0}(p)$ is zero. Indeed the coefficient of a monomial indexed by a nonempty row set $M$ is the sum of evaluations at all subsets of $M$, other row variables set to zero. Pair these subsets by toggling the chosen row. For arbitrary patterns of the two remaining slots on $J_-(P)$, extend them to centralizer labels using (1) and the definition of $U_i$. In each pair the change of the full displacement is a flip of a stabilizer in $P$ by Section 2. No omitted center outside $B_{R_0}(p)$ can see the toggle. This proves vanishing in $D(P)$ for every pattern of the other slots and hence as a coefficient tensor. Join each such zero-sum zero-chain inside the ball by reduced degree-zero exactness. Enlarging as before gives $b_i$.

**Pairwise comparison.** In $T_{ij}$ the chain $b_i+b_j$ is a one-cycle up to error at step 1. Fill it at step 2 by a two-chain $e_{ij}$ up to error. In $T_{123}$ the sum $e_{12}+e_{23}+e_{31}$ is now a two-cycle up to error. The degree-two assertion makes that sum zero up to error at step 3. This is where the absence of nonzero local two-cycles is required.

**Simultaneous descent.** On each nonerror two-cell at step 3 there are coefficients $e_i\in T_i$ such that $e_{ij}=e_i+e_j$. Indeed split each $F_i$ as $U_i$ plus a complement on that cell. Decompose by the set of slots using the complements. A component with two complement slots can occur on only one edge $ij$ and must be zero by the triangle relation. A component with one complement slot $i$ occurs equally on its two incident edges and is assigned to $e_i$. In the component with no complements set $e_1=0$, $e_2=e_{12}$ and $e_3=e_{31}$. This gives the asserted decomposition. Set the coefficients on error cells to zero.

The three one-chains $b_i+\partial e_i$ now coincide off error cells in $T_{123}$. Their common coefficients belong to $\bigcap_i T_i=T_\varnothing$ by the same cellwise splitting. Set the common chain to zero on error cells. We have obtained a one-chain $b_*$ in $UUUD$ with $\partial b_*=a$ up to error at step 3.

**Local lifts.** Lift $b_*$ edge by edge from $D$ to $E$. Use the original bit functions of $b$ to lift $a$. The difference between that lift of $a$ and the boundary of the lifted one-chain, at each nonerror vertex $v$, lies in the space of functions with values in the flips of stabilizers supported inside $B_{R_3}(v)$. Choose for each such value one signed output stabilizer $S_v$ there, choosing the identity at zero. These choices are functions of the three labels inside $B_{R_3}(v)$ and are identity when any local argument is zero. Put $S_v=I$ on error vertices. Every omitted vertex term evaluates to zero when the labels vanish within $L_3+R_3$ of $B$. By (1), evaluation commutes with the face maps, and all edge contributions cancel after extension to the full qubit set. Thus on those cleaned labels,
$$
                   b=\sum_v \operatorname{flip}(S_v).              \tag{4}
$$
Every $S_v$ is defined on all centralizer labels. Only (4) requires cleaning.

## 4. Scalar transfer and the logical conclusion

Fix a vertex order and put $S=\prod_v S_v$. Write each $S_v=e^{2\pi\mathrm i c_v} X^{p_v} Z^{q_v}$. Its sign is the actual stabilizer sign in this convention. The phase of $S$ on $|t\rangle$ is
$$
 h_S=\sum_v\left(c_v+\tfrac12 q_v\cdot t\right)
                      +\tfrac12\sum_{v<w} q_v\cdot p_w
                        \quad\text{in }\mathbf R/\mathbf Z .       \tag{5}
$$
The cross terms use only pairs with intersecting qubit balls, so each can be read inside a radius-$2R_3$ ball about a common qubit. Each term is zero if any of its three restricted inputs is zero. Formula (5) is defined even before cleaning. On labels vanishing within $L_3+R_3$ of $B$, equations (3) and (4) give identical output strings for $W$ and $S$ on $|t\rangle$.

Scalar transfer needs control on **all** stabilizer triples, including those that meet the exceptional region.

At each error vertex in the last lift of Section 3, retain its entire residual $E$-valued function. Their sum $b_{\rm err}$ is supported within $L_3+R_3$ of $B$ and reads all three labels only there. For all labels we have $b=\operatorname{flip}(S)+b_{\rm err}$. If all three labels are stabilizers, $b$ is the flip of an output stabilizer, by the projector argument of Section 2 on the full set. Hence $b_{\rm err}$ is also such a flip, possibly requiring a nonlocal Z part. Choose once for each such flip an output stabilizer realizing it, with the identity for zero. Let $h_{\rm err}$ be the phase of that stabilizer on $|t+\operatorname{flip}(S)\rangle$.

Write $S_{\rm err}$ for the chosen stabilizer, with Z part $q_{\rm err}$. Because $S$ and $S_{\rm err}$ commute,
$$
             q_{\rm err}\cdot\operatorname{flip}(S)
                  =\Big(\sum_v q_v\Big)\cdot b_{\rm err}
                             \quad\text{in }\mathbf F_2 .
$$
Thus $h_{\rm err}$ is the phase of $S_{\rm err}$ on $|t\rangle$ plus $\tfrac12(\sum_v q_v)\cdot b_{\rm err}$. The latter needs only centers within $L_3+2R_3$ of $B$, so the entire correction reads labels within $L_3+3R_3$ of $B$. On triples for which $b_{\rm err}$ has no stabilizer lift define the correction to be zero. In all cases it is zero when one label vanishes in this exceptional region. The same definition applies if $B$ is empty, with zero correction.

On every stabilizer triple,
$$
                              h-h_S=h_{\rm err}.                 \tag{6}
$$
Indeed $W$ and $S_{\rm err}S$ fix the output code and have the same output string at $t$. Their phases there must coincide, by applying the code projector on the left and using the nonzero projection of $|t\rangle$.

Use the scalar transfer proof with initial radius $R_4=3R_3$, row radius $\rho$, and the three pairs $A_i\subseteq C_i$, one per slot. The summands of $h-h_S$ obey its locality requirement because $R_4-\rho\ge2R_3$ and because of Section 2. There is only a minor change for (6). The initial zero-chain in the three free factors now has total coefficient a function of row variables with centers within
$$
                   L_3+3R_3+\rho \ \le\ 2R_4
$$
of $B$. Start the exceptional width in that proof at $R_4$. In the zero-chain joining step, every monomial whose chosen anchor is farther than this width plus the current radius, namely $2R_4$, from $B$ still has total coefficient zero. This follows by independence of row monomials, since the right hand side of (6) does not read that anchor. All other monomial chains are discarded within the next exceptional width as in the transfer proof. The four subsequent enlargements are unchanged. The final exceptional width is $R_4+(R_9-R_4)=R_9$ and evaluation uses only the radius-$2R_9$ neighborhood. Thus $h=h_S$ on the cleaned labels of (1).

For these labels, (4) and equality of phases imply $W|t\rangle=S|t\rangle$. This holds for every supported $t$, with the choice of $S$ allowed to vary with $t$. Let $\Pi'$ be the output code projector. Then $\Pi' W|t\rangle=\Pi'|t\rangle$ for every such $t$. The same is true for unsupported strings because $W$ preserves the code. Consequently $W$ acts identically on $\mathcal Q'$. By (1) and invariance of the logical action under label changes by stabilizers, this conclusion holds for all centralizer triples.

Finally, for every $x,y$, the logical commutator $[V_x,P_y]$ commutes with all output logical Paulis and is therefore scalar. Thus $V_x$ is a simultaneous eigenoperator for conjugation by the logical Paulis. The logical Pauli basis has distinct characters under these conjugations, so $V_x$ acts as a logical Pauli up to phase. This proves the theorem. To obtain a physical witness, decode the two stabilizer codes by Clifford changes of basis, implement the induced logical Clifford on the free qubits and undo the output decoding.

OpenAI Codex assisted with proof development and verification.
