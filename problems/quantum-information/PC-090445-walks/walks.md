# Linear-size inverse adders from branching walks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We study the line-encoder approach to [PC-90445](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90445). The earlier [individual inverse adder](https://github.com/QingyunQian/OpenProblemHunter/blob/b5298b6d25e8bd6ac5b7b0db9ed533a848499557/problems/quantum-information/PC-090445-inverse-subspaces/inverse.md) follows one orbit. Here different products need not agree on the intermediate subspaces. The essential point is to build compressed products by **prepending** steps and to collect them by **removing the last** step. These are two different trees on the same words.

## 1. A sufficient condition

Let $G=A\rtimes H$, $A=\mathbb F_2^d$, $g=|G|$. Use left multiplication on the binary group algebra. For a subspace $U\le A$ write $N_U=\sum_{u\in U}[u]$. Take a directed multigraph on a fixed number $r$ of registers with a bounded number of edges. Each edge carries a map
$$
                    T_e=N_{U_e}[s_e],\qquad
             s_e\in G,\quad 1\le\dim U_e\le D
$$
with $D$ bounded. Add the edge maps from each source to each target to obtain the block matrix $T$. A word $w=e_1\cdots e_j$ is a composable matrix product $T_{e_1}\cdots T_{e_j}$, so the rightmost edge acts first. Its cost index is $k(w)=\sum_i\dim U_{e_i}$. Include one empty word of cost index zero per register. Use only words whose individual product is nonzero, before summing different words. Put
$$
                       L=\sum_{w\ {\rm used}} 2^{-k(w)} .
$$

**Theorem 1.** The matrix $M=I+T$ is invertible. For $M^{-1}$ and its transpose there are exact CNOT adders of size $O(gL)$, depth $O(d+1)$ and workspace $O(gL)$ bits. The workspace may have arbitrary initial state and is restored. In particular a uniform bound on $L$ gives linear size and logarithmic depth. Constants can depend on the fixed register and edge bounds and $D$. A right-translation version follows by inverting the addresses, with translated subspaces conjugated as needed.

There is no bound on the classical preprocessing here. A CNOT adder implements $(x,y)\mapsto(x,y+M^{-1}x)$ on disjoint source and target registers. This is a subroutine, not an encoder on the block qubits.

**Products.** Conjugation by $s$ induces a linear map on $A$, denoted $sU$. Over the binary field
$$
 N_U N_V =
 \begin{cases}
       N_{U+V} & U\cap V=0,\\
       0       & U\cap V\ne0 ,
 \end{cases}
$$
since every point in the sum has multiplicity $|U\cap V|$. Thus a used word has $T_w=N_{U_w}[s_w]$ with $\dim U_w=k(w)$, and
$$
               U_{ew}=U_e\oplus s_e U_w,\qquad
               U_{we}=U_w\oplus s_w U_e                      \tag{1}
$$
for used extensions. Every contiguous part of a used word is used. All words with $k>d$ vanish, giving $T^{d+1}=0$ and $M^{-1}=\sum_{j=0}^d T^j$.

**Forward computation.** Copy the inputs to the empty words. At word $w$ store $T_w$ applied to the input of its source register. This vector is constant on the sets $U_w x$ for $x\in G$, so one stores $g2^{-k(w)}$ bits. Build $ew$ from $w$. For an address $x$ take the XOR of the parent entries at
$$
                       s_e^{-1}[u]x,\qquad u\in U_e .
$$
These are representatives of the distinct parent cosets in the preimage of $U_{ew} x$ under left translation by $s_e$, by the first identity in (1). The parent entries are partitioned into groups of $2^{\dim U_e}$ for this extension. They add to the fresh child bits in constant matching depth. Multiple extensions reuse a parent a bounded number of times, so every length level takes constant depth.

**Collecting.** Now use the other tree, working from longer words to shorter. Add the accumulated table of $we$ into that of $w$ by inclusion of constant-function spaces. This is well defined by the second identity in (1), with no rotation of output addresses. Each bit fans out to $2^{\dim U_e}$ entries by CNOTs. The destinations of the word and its prefix are the same register even when the sources differ. Induction from the leaves gives the sum of all extensions of each prefix, including the prefix itself. At empty words these are exactly the output vectors. Every path is counted with its original multiplicity over the binary field. No sharing of subspaces between siblings is required.

Each edge of either tree costs a bounded multiple of the child table size in gates. Each level has bounded depth, and there are at most $d$ levels. Add the resulting roots into the destination and reverse the computation. This proves the bounds with clean workspace.

For completeness let $F$ be the reversible linear map on the tables doing just the forward and collecting stages, $J$ the injection at the input roots and $P$ selection of the output roots. Then $PFJ=M^{-1}$. For a bank initially holding $z$ add both $PF(z+Jx)$ and $PFz$ to the target, restoring the bank after each by reversal and undoing the injection where used. The contributions of $z$ cancel. This proves the claim for arbitrary borrowed bits, including entangled ones by linearity of the quantum operation on basis states. The transpose is $J^TF^TP^T$. Reverse gate order and swap control and target to implement $F^T$ with the same bounds.

## 2. Criteria allowing noncommuting branches

A sufficient condition is that the number of used words of cost index $k$ is $O(\rho^k)$ for fixed $\rho<2$. It suffices to bound words avoiding any known vanishing subproducts. Examples include the following.

* With one register, two edges of dimension one, and the first projected group element of order bounded by $a$, the product of $a+1$ copies of that edge vanishes. Its first direction would be repeated. There are at most $(2^{a+1}-1)^j 2^i$ allowed words at length $(a+1)j+i$, $0\le i\le a$, by disjoint chunks. The other element need not commute with the first. This includes an involution and an arbitrary second generator.
* If every edge has dimension at least two and each register has at most three outgoing edges, the weight sum is bounded by $r\sum_{j\ge0}(3/4)^j$ even without testing cancellations.

The [dihedral example](dense.md) gives a single five-term scalar matrix with every inverse column of weight at least $g/96$. The [distance obstruction](distance.md) explains why this density by itself is insufficient. In particular the quotient of $I+T$ is the identity, a restriction for use as the entire Tanner pivot. The theorem still applies to such inverses as factors.
