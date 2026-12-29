# A commuting CSS check modification and a rank bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result for [PC-90445](https://github.com/OpenRSI-Foundation/physics-commons/issues/3533).** A CSS check modification may permit fast substitution on one side of the code. Below is a condition under which *all* words produced by the modified substitution can be completed to normalizers of the original code. This gives a distance obstruction without the block-diagonal check assumption of [the two-circuit construction](quotient.md).

## 1. A local correction test

Take binary check matrices on two coordinate registers $V,W$,
$$
        H_X^T=\binom{A}{J},\qquad H_Z=[B\ C],\qquad BA=CJ.
$$
Here $A,J$ have a common domain, and $B,C$ have a common codomain. Assume $B$ has full row rank. For $K$ a set of positions in $W$, let $C_K$ denote the corresponding columns of $C$. Let $D$ have the shape of $B$ and satisfy

* $B'=B+D$ has full row rank,
* the number of nonzero columns of $D$ is less than $d_Z$,
* $\operatorname{im}(DA)\subseteq\operatorname{im}C_K$.

For instance, $DA=CJ'$ with at most $s$ nonzero rows of $J'$ gives such a $K$ of size at most $s$. There is no triangularity or rank assumption on $J,J'$.

**Lemma.** Every $v'\in\ker B'$ satisfies
$$
                  Dv'\in\operatorname{im}(DA).
 \tag{1}
$$
Thus there is a $w$ supported on $K$ with $(v',w)\in\ker H_Z$.

**Proof.** Put $U=\ker (DA)^T$. For $p\in U$ the $Z$ operator $(D^Tp,0)$ is in $\ker H_X$. Its weight is less than $d_Z$, so there exists $q$ with
$$
             D^Tp=B^T q,\qquad C^Tq=0.
$$
Since $B$ has full row rank, $q$ is unique and depends linearly on $p$. Also $q\in U$ because $\operatorname{im}(DA)\subseteq\operatorname{im} C_K$. On $U$ consider the linear map $p\mapsto p+q$. It obeys
$$
              D^T(p+q)=(B')^Tq.
$$
If $p+q=0$ then $q=0$ by full row rank of $B'$, so also $p=0$. The map is therefore onto $U$. For $v'\in\ker B'$ we get $(p+q)^TDv'=0$ for every $p\in U$. Surjectivity proves (1). Now $Bv'=Dv'$ is in the image of $C_K$, which supplies the claimed $w$. $\square$

The use of the map on $U$ is essential to this proof. Small support alone initially shows that $Dv\in\operatorname{im}(DA)$ for $v\in\ker B$. The lemma applies to $\ker B'$ instead.

## 2. A dimension and distance consequence

Write
$$
             k_0=\dim\ker B-\dim A(\ker J).
$$
The second space lies in $\ker B$ by commutation. This parameter counts the logical classes having representatives $(v,0)$. If $J$ is surjective then $k_0$ is the full number of logical qubits, since every $W$ component can be removed by a stabilizer.

If $|K|< k_0$ and $\ker B'$ has a spanning set of vectors of weight at most $t$, then
$$
                         d_X\le t+|K| .
 \tag{2}
$$
Indeed, a $v'$ whose chosen completion $(v',w)$ is a stabilizer belongs to $A(J^{-1}\mathbb F_2^K)$, with $\mathbb F_2^K$ embedded in $W$ by zero extension. This space has dimension at most $\dim A(\ker J)+|K|$ by taking the image of $J$ on the preimage. This is less than $\dim\ker B'=\dim\ker B$. Some vector in the spanning set has no stabilizer completion supported on $K$. Apply the lemma to obtain (2).

More precisely, choosing the $w$ linearly by solving on $C_K$ gives a map from $\ker B'$ to the original $X$ logical quotient of rank at least $k_0-|K|$. Thus one may use $k_0-|K|$ independent logical completions of the short spanning vectors.

## 3. Deleting edges in triangular substitutions

Suppose $B$ expresses all nonsource equations in a feedforward circuit, with a coordinate for every intermediate variable among the columns of $B$. In suitable coordinates each nonsource equation has its own target with coefficient one and otherwise contains only predecessors. In the notation of [the two-circuit proof](quotient.md) this is the nonsource part of $I+D_{\rm full}$. For each block of edges $e$ let $D_e$ contain just those off-diagonal entries. Suppose these blocks partition the off-diagonal entries, each block linking a single ordered pair of vertices of the circuit graph, and there are sets $K_e$ satisfying
$$
           \operatorname{im}(D_e A)\subseteq\operatorname{im} C_{K_e},
           \qquad \sum_e(\|D_e\|_0+|K_e|)=O(N).
 \tag{3}
$$
Here $N=\dim V+\dim W$ and the subscript zero denotes the number of ones. We assume bounded column weights of $D_{\rm full}$, $k_0=\Omega(N)$ and $d_Z=\Omega(N)$.

Any deleted set $S$ of weight $o(N)$ in (3) gives $D=\sum_{e\in S}D_e$ and $K=\bigcup_{e\in S}K_e$ satisfying the lemma and the strict size condition in (2). The modified matrix $B'$ still has its triangular pivots. With longest remaining path length $h$ and $L=\max(2,1+\max_j |D_{\rm full}e_j|)$, a spanning set of $\ker B'$ consists of the unit source trajectories of weight at most $L^{h+1}$. At original depth $O(\log N)$ the binary-label deletion in Section 4 of [the two-circuit proof](quotient.md) removes blocks of weight $O(N/\log\log N)$ leaving $L^{h+1}\le\sqrt N$. Consequently
$$
                d_X=O(N/\log\log N).
$$
For consecutive layers only, the residue-class argument there gives $d_X=O(N/\log N)$.

The extra assumption (3) asks for small correction supports for the **individual** edge blocks. Commutation gives an identity for their whole sum together with the target entries. It does not imply (3). The proof therefore supplies a restriction on substitution-based constructions, not a general lower bound on Clifford encoding size.

## 4. Individual corrections for simultaneous changes

For the triangular setting there is a stronger result. It needs **no lower bound on** $k_0$ and works at **any circuit depth** under (3). We will now assume only that the CSS code has at least one logical qubit. Index the vertices in strict topological order. A nonsource row block at $i$ consists of the identity on its target variables, and off-diagonal entries at earlier vertices. Multiple sources are allowed. For edge block $e:j\to i$, $D_e$ maps from the variables at $j$ to the equations at $i$ with zeros elsewhere.

Delete a set $S$ of edge blocks, each with fewer than $d_Z$ occupied columns, and obeying the first condition of (3). There is no restriction on the **total** weight of these edges. Put $B'=B+\sum_{e\in S}D_e$. For each $e\in S$ fix a linear operator $L_e$ on the row-coordinate space of $B$, with values supported on $K_e$, satisfying
$$
                 C L_e y=y\qquad(y\in\operatorname{im} D_e A).
$$
Choose any linear extension from that subspace. Define the involution
$$
            \Psi(v,w)=\left(v, w+\sum_{e\in S}L_eD_e v\right).
 \tag{4}
$$

**Simultaneous correction theorem.** The map $\Psi$ sends $\ker[B\ C]$ bijectively onto $\ker[B'\ C]$.

**Proof.** For an original normalizer $(v,w)$ and $p\perp\operatorname{im}(D_e A)$, the small $Z$ operator $(D_e^Tp,0)$ is a stabilizer, hence $p^TD_e v=0$. Thus $D_e v\in\operatorname{im} D_e A$ for every deleted edge, and (4) sends the original kernel into the new kernel.

For the reverse direction take $(v,w)\in\ker[B'\ C]$. We prove $D_e v\in\operatorname{im}D_e A$ for every deleted edge, by induction on its **tail** $j$. As before take $p\perp\operatorname{im}(D_e A)$ and write
$$
                D_e^T p=B^Tq,\qquad C^Tq=0 .
$$
The vector $q$ is supported only at equation blocks $i\le j$. Otherwise its last nonzero block beyond $j$ would contribute that same nonzero value to the corresponding target block of $B^Tq$, since no later rows occur. This would contradict support of $D_e^T p$ on the tail $j$. It follows that
$$
             p^T D_e v=q^TBv=\sum_{f\in S}q^TD_f v .
$$
Every possibly contributing $f$ has head at most $j$ and hence tail strictly earlier than $j$. By induction $D_f v\in\operatorname{im}D_f A\subseteq\operatorname{im} C$, so $q^T D_f v=0$. This includes the base case with no contributing $f$. Double orthogonality establishes the induction. Now (4) sends the new kernel into the original kernel, and its square is the identity. $\square$

This argument treats the whole $X$ normalizer, with arbitrary $W$ coordinates. There is no need to identify the stabilizers of a modified code.

## 5. Any depth and any positive number of logical qubits

Order edge blocks by nonincreasing weights $a_e=\|D_e\|_0+|K_e|$. Write $a_i$ for the ordered weights, padded with zeros. Define
$$
 T=\sum_i a_i,\quad \Delta=\max_j |D_{\rm full} e_j|,\quad
 L=\max(2,1+\Delta),\quad c=1+\max_j |C e_j|,
$$
using weight zero when there are no columns. Let $d=\min(d_X,d_Z)$. For every nonnegative integer $m$ we have
$$
              d\le c L^{m+1}+1+
                         \sum_{i=m+1}^{m+c L^{m+2}}a_i .
 \tag{5}
$$

Indeed keep just the first $m$ blocks. If $a_{m+1}\ge d_Z$, (5) holds immediately. Otherwise (4) applies simultaneously to **all** omitted edges. A generating set for the new kernel $\ker[B'\ C]$ is obtained by choosing a unit on either a free source coordinate or a $W$ coordinate and solving by forward substitution for the nonsource variables. The initial right-hand side, including the chosen source coordinate, has weight at most $c$. With at most $m$ edges the longest path has length at most $m$, so each generated $(v,w)$ obeys $|v|\le cL^{m+1}$ and $|w|\le1$.

For each such vector at most $\Delta|v|\le cL^{m+2}$ omitted edges have $D_e v\ne0$. The fixed linear map (4) therefore adds at most the sum in (5) to its weight. The resulting vectors span the full original kernel by the theorem. At least one must be a nontrivial logical operator, since the original code has positive dimension. This proves (5).

Set $m_0=0$ and $m_{j+1}=m_j+cL^{m_j+2}$. As in [Section 5 of the two-circuit proof](quotient.md), the sums in (5) on successive intervals are disjoint. Consequently for any $s\ge1$,
$$
                 d\le c L^{m_{s-1}+1}+1+T/s .
$$
If $c,L$ are bounded constants and $T=O(N)$, the same iterated-logarithm estimate gives $d=O(N/\log^*N)$. At depth $O(\log N)$ the argument of Section 3, now using the whole corrected generating set (4), gives $d=O(N/\log\log N)$ without any condition on $k_0$ or the asymptotic size of $d_Z$. Indeed the weight of the binary-label deletion is either already an upper bound on $d_Z$, or every deleted edge individually satisfies the strict requirement and the $X$ bound follows.

The proof uses (3) essentially. Its correction supports may depend on the edge, but the correction maps in (4) are fixed for all kernel vectors. A separate choice for each vector, without proving that the lifted vectors span, would not give (5).

## 6. Finite checks

The [kernel test](check_deletion.py) uses the path and gauge coordinates from Section 7 of [the circuit example](quotient.md), with a shortcut from every vertex having a vertex two steps later to that later vertex. Each shortcut copies one path coordinate into the receiving gauge coordinate. The corresponding $K_e$ is the single gauge position in the receiving $W$ block. The same argument as in the circuit example gives $d_Z=b$ for path size $b$. The test constructs the full binary checks and verifies (4) on bases of both kernels, including the rank and existence of a nontrivial completed logical for every subset of shortcuts. Removing an active shortcut without applying its lift gives a nonzero syndrome. Run `python3 -B -Werror check_deletion.py` with Python 3.10 or newer and assertions enabled. The [saved output](deletion_checks.txt) covers $56$ different edge subsets across the three examples.
