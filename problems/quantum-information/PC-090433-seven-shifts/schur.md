# Two ranks of pure-Z checks and an enlarged CSS pair

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

These are necessary conditions for [PC-90433](https://github.com/OpenRSI-Foundation/physics-commons/issues/3548) at arbitrary check weights. Use the original $n$ coordinates and the spaces $A,C,S$ and matrix $B$ from [the binary reduction](README.md). Here $d\ge2$, $k\ge1$. For spaces of words $E,F$ write $EF$ for the span of their coordinatewise products. Define
$$
        P_1=A,\quad P_2=AC,\quad P_3=AC^2,
        \qquad S_j=S\cap P_j^\perp .
$$
Then $S_1=S$, and for $j=1,2$,
$$
        \dim(S_j/S_{j+1})\ \ge\ G(k,d)-\lfloor n/d\rfloor,           \tag{5}
$$
where $G$ is the binary Griesmer sum in [the length bound](README.md).

If $A$ is spanned by flips of weight less than $d$, then $P_j=A^j$. In this case the first quotient measures the rank of the pairings
$z\mapsto ((a,a')\mapsto z\cdot aa')$
on pure-Z stabilizers and the second the rank of the trilinear pairings on the kernel of the first. In particular each rank must be linear for an asymptotically good family. The second condition rules out, for instance, having every pure-Z stabilizer in the kernel of the pairings on two flips also annihilate every triple product. The ranks concern subspaces of stabilizers. They do not require pure-Z checks to occur separately in a specified non-CSS presentation.

## Proof

The chain $A\subseteq P_2\subseteq P_3$ follows from binary squaring. All three spaces are annihilated by $B$ by (2), and $B$ has kernel $A$ on $C$. It follows that $P_j\cap C=A$. As $S_j=(C+P_j)^\perp$, the rank on the left of (5) is precisely $\dim P_{j+1}-\dim P_j$.

We use the product dimension inequality of [Mirandola and Zémor, Theorem 3.3](https://arxiv.org/pdf/1501.06419#page=7). In the form needed here, suppose $EF$ is active at every coordinate. Split the coordinates into indecomposable direct summands of $EF$, meaning maximal decomposition into pieces whose separate coordinate projections preserve the space. If there are $c$ pieces, then
$$
                         \dim EF\ge\dim E+\dim F-c.                 \tag{6}
$$
Over the binary field the dimension of the stabilizing algebra in the cited result is exactly $c$, since multiplication by any binary word projects to a subset. A short direct verification is included below.

For $j=1$ or $2$ take the components of $P_{j+1}=P_j C$ on its active coordinates. Let $D$ be the union of the components of size at least $d$. For each smaller component $J$, every $a\in A$ has zero extension of $a|_J$ in $P_{j+1}$. Hence each address restricted to $J$ with zeros elsewhere belongs to $A^\perp$, and by distance belongs to $S$. Inactive sites may likewise be deleted one at a time. Every address punctured to $D$ therefore induces the same functional on $C$ as before. In particular
$$
                    \dim C|_D=\dim A|_D+k\ge G(k,d).
$$
For equality use the $k$ independent functionals on the punctured quotient, which has dimension at most $k$. For the bound take an information set of $C|_D$. The words supported there and orthogonal to $A$ form a $k$-space independent modulo $C^\perp$, just as in (3).

Projecting both $P_j,P_{j+1}$ onto $D$ cannot increase the dimension of their quotient. The product of the projected factors is exactly $P_{j+1}|_D$, with at most $\lfloor n/d\rfloor$ components. Apply (6) there to obtain (5).

Finally, suppose $a$ is a spanning flip of weight less than $d$. Every element of $C$ agrees on its support with an element of $A$. Indeed the orthogonal complement of the restriction of $A$ consists of the restrictions of words of $A^\perp$ supported there. These all belong to $S$, so the restriction of $C$ has the same orthogonal complement. Products with $a$ as one factor therefore permit replacement of all remaining $C$ factors by elements of $A$. This proves $P_j=A^j$ under the stated assumption.

## Direct verification of the product bound

Use columns $u_i,v_i$ of generator matrices for $E,F$, respectively. The rank-one matrices $u_i v_i^\top$ are columns of a generating matrix for $EF$ in tensor coordinates. Take a basis of these matrices and connect the basis indices used together in any expression of a nonbasis column. In each resulting connected component include its corresponding nonbasis columns. These are the direct summands of $EF$. Indeed their column spans form a direct sum, while any further direct split must keep each nonbasis column together with every basis term used in it.

Within a component, start with one basis column. The ranks of the two factor sets sum to two. As long as the component is not exhausted, choose an expression involving both old and new basis terms. If there are $t$ new basis terms, form two matrices $U,V$ with columns the corresponding factors of these $t$ terms together with the nonbasis term. Then $UV^\top$ is a nonzero sum of old basis terms. Project the two factors modulo their respective old spans, giving $U',V'$. We have $U'V^\top=0$ and $U(V')^\top=0$. Therefore
$$
                   \operatorname{rank}U'+\operatorname{rank}V'\le t+1.
$$
Equality would make the row spaces of $U',V'$ exact orthogonal complements. The two displayed zero products would then force the row spaces of $U,V$ to equal those of $U',V'$, respectively, contradicting $UV^\top\ne0$. Thus the two factor ranks increase by at most $t$. After all basis terms have been covered, every remaining nonbasis term already has both factors in the corresponding spans by its matrix expression. A component with $b$ basis terms contributes at most $b+1$ to the sum of the two ranks. Summing proves (6).

## The enlarged CSS pair

There is also a CSS code with X checks $P_2$ and Z checks $S_2$ on the original sites. It encodes $k$ qubits since $S_2^\perp=C+P_2$ and $C\cap P_2=A$. Its Z distance is at least $d$, because a nontrivial Z word lies in $P_2^\perp$ outside $S$ and hence in $A^\perp\setminus S$.

For the X distance let $x=v+p$ with $v\in C\setminus A$ and $p\in P_2$. Pick $i$ with $b_i\cdot v=1$. Then $b_i x$ is orthogonal to $A$ by (2) and binary squaring, and
$$
                          (b_i x)\cdot v=b_i\cdot v=1
$$
since $p v\in P_3$. Thus $b_i x$ is a nontrivial Z logical of the original code, and $|x|\ge d$. When a generating set of flips has bounded weight below $d$ and bounded participation, its pairwise products give X checks with both bounds still constant. This argument provides no such guarantee for generators of $S_2$.

OpenAI Codex assisted with research, proof development and verification.
