# Exact asymmetric distances of the 480-qubit magic tricycle code

Qingyun Qian and Huai-Ming Yu

## Theorem

For the check matrices in [PC-90493](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90493),

$$
(d_X,d_Z)=(40,14), \qquad d=14.
$$

This is a computer-assisted proof. The finite exclusions below are reproducible from the two source implementations. The counts and digests are comparison data. The proof requires running an exhaustive exclusion or otherwise verifying it.

### 1. Convention and two upper witnesses

Use zero-based site number $160s+40i+8j+k$ in sector $s$ at $(i,j,k)\in G=\mathbb Z_4\times\mathbb Z_5\times\mathbb Z_8$. In order the three shift supports are

$$
\begin{aligned}
a&=((2,0,5),(2,1,4),(3,3,4),(3,4,3)),\\
b&=((2,0,3),(2,4,6),(3,0,5),(3,1,2)),\\
c&=((0,1,5),(1,0,4),(2,4,4),(3,2,5)).
\end{aligned}
$$

Column $u$ of $A$ is supported at $u+a$, and likewise for $B,C$. The matrices are

$$
H_X=[A^T\ B^T\ C^T],\qquad
H_Z=\begin{bmatrix}C&0&A\\0&C&B\\B&A&0\end{bmatrix}.
$$

The commuting shifts and characteristic two give $H_ZH_X^T=0$. Binary elimination gives ranks 155 and 310. The code therefore encodes 15 qubits. The all-ones vector is in each row space. In fact each separate block indicator belongs to the row space of $H_Z$. [generate.py](generate.py) verifies these statements and the metachecks from the group data. This parity test also appears in the [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3718). It makes both sector distances even.

Take $u$ to be all sites $320,\ldots,359$. This is the single-layer construction already described on [QArena](https://qarena.ai/b/lightop). The only nonzero block is block 2 with $i=0$. In both $a$ and $b$ the first coordinates come in pairs, so every translate contributing to $H_Zu$ has even overlap. Take $v$ supported at

$$
17,\ 21,\ 40,\ 111,\ 116,\ 154,\ 309,\ 316,\ 332,\ 345,\ 359,\ 402,\ 408,\ 422.
$$

To check $H_Xv=0$, for each support site $(s,t)$ toggle the four cells $t-p$ with $p$ in the support indexed by $s$ above. The resulting set is empty. Both [X.json](X.json) and [Z.json](Z.json) can be checked directly. The overlap is precisely $\{332,345,359\}$, so the dot product is one. Since each vector annihilates the opposite checks, this same dot product proves that neither is a stabilizer. It remains to exclude weights through 38 and 12 respectively.

### 2. Reducing the finite search to three roots

Write $H$ for the syndrome matrix, $S$ for the stabilizer matrix in the sector being tested. Thus $(H,S)=(H_Z,H_X)$ for X and $(H_X,H_Z)$ for Z. Use row vectors as binary supports. Assume a minimum nontrivial support $W$ exists within the indicated cap $w$. We show that a path to a translate of such a support must survive every reduction below.

* Translation acts transitively inside each block and permutes both sets of checks. Translate any chosen point in the first occupied block to its cell zero. The three cases have roots $0,160,320$, with all preceding blocks forbidden. We do not require the word to have a period.
* Every row $g$ of $S$ obeys $2|W\cap g|\le |g|$. Otherwise $W\mathbin{\triangle}g$ represents the same nonzero class at lower weight. As the selected support grows, discard an addition if it would violate this inequality. Equality is allowed.
* A nonempty proper subset of $W$ cannot have zero syndrome. If it were nontrivial it would contradict minimality. If it were a stabilizer, removing it would do so. Thus a closed node can be tested immediately and need not be extended.

At a node let $T$ be the selected support, $F$ the forbidden set including $T$, $V$ its complement, and $U$ the rows of $H$ meeting $T$ oddly. At a nonclosed node select any row $j\in U$. A completion needs at least one member of $j\cap V$. In increasing order of sites, select one such member, forbid the earlier ones, and recurse with the new syndrome. The child indexed by the first member in the proposed completion retains that completion. There is no requirement that exactly one member of the row be selected. This gives completeness by induction whenever the budget test below is sound.

At a closed node the primary search XORs the 15-bit column labels over $T$. To obtain them extend the row basis of $H$ to a basis of $\ker S$ using 15 new rows. Their columns are the labels. Since $T$ is already orthogonal to $H$, vanishing XOR is equivalent to orthogonality to $\ker S$, i.e. membership in $\operatorname{row} S$. The alternative search directly reduces $T$ against the rows of $S$.

### 3. Integer completion bound

This is a version of the weighted-check method in [Lee, QEDist, Appendix A](https://arxiv.org/abs/2611.21709). The following prescription specifies the certificate generated inside each node. It uses only integers.

Let $x_q$ for $q\in V$ be binary variables of a putative completion. Odd rows require $\sum_{q\in j\cap V}x_q\ge1$. Even rows $c$ require, for each $t\in c\cap V$,

$$
\sum_{q\in(c\cap V)\setminus\{t\}}x_q-x_t\ge0.
$$

Indeed a selected $t$ needs at least one further addition on that row. Form a nonnegative integer combination of these inequalities with right side $L$ and coefficients $b_q$. With $D=840$, if $b_q\le D$ for each available $q$, every completion obeys

$$
L\le\sum_{q\in V} b_q x_q\le D\sum_{q\in V} x_q.
$$

Negative coefficients are harmless. Reject if $L>D(w-|T|)$. An odd row with no available site is immediately impossible. Also $|U|$ cannot exceed the remaining budget times the column weight of $H$.

Here is how the code constructs this combination.

1. Let $m_q$ count the odd rows containing available site $q$. Price odd row $j$ at $D/\max_{q\in j\cap V}m_q$. The possible denominators are 1 through 8, all divisors of 840. Each available site receives at most $m_q D/m_q=D$ in total if $m_q>0$, and zero otherwise.
2. Visit the odd rows again. Increase the row price by the least remaining slack $D-b_q$ of its available members. This preserves the coefficient bound. Both steps add the prices to $L$.
3. For another increase on $j$, try to free up to 210 units at a time. For a site $t$ with insufficient slack, choose an incident even row $c$. Add its inequality above with multiplier at most the minimum slack among the other available sites of $c$. This adds slack at $t$ and consumes the same amount at each other available site in $c$. It leaves $L$ unchanged. After transfers, **recompute the minimum slack on the whole odd row** before increasing its price. This matters when two rows have several common sites. Even if no increase follows, all performed transfers remain valid.

All scratch values for forbidden columns are irrelevant to the inequalities. The primary program uses a finite initial slack for them in step 3, which can at most limit the attempted increase. It never transfers toward a forbidden site in a way that uses negative slack. Every transfer or price increase is bounded by current slack where it is spent. For the row choice only, minimize the sum of the incident available $m_q$. Neither an optimal bound nor a particular choice of row is needed.

### 4. Exhaustive computation

Run the commands in the [README](README.md). The fixed input hashes and output are in [check_output.txt](check_output.txt). The primary implementation [search.cpp](search.cpp) maintains an active list of odd rows, a reverse index, exclusion counts and stabilizer occupancies. It sorts the active list through depth six and checks for empty rows before touching shared degree counters. Sibling exclusions are undone only after the entire chosen row is processed.

The serial X traversal to depth six yields 8,939 ordered prefixes. Prefix number $i$, counted from zero, is assigned to worker file $i\bmod1024$. Every process enumerates and exports the entire ordered list, visiting only its own subtrees. The script compares **every list byte for byte** to the serial list. [aggregate.py](aggregate.py) verifies all expected assignments, node counts and row lengths. Counts above the split are included once. [shards.txt](shards.txt) records the 1,024 outputs. The Z search is serial.

[second.cpp](second.cpp) constructs the rows by signed shifts, copies the support, forbidden set and syndrome for each child, recomputes local degrees and uses a low-pivot stabilizer basis. It generates jobs once in memory and distributes them by an OpenMP loop. [prefixes.cpp](prefixes.cpp) compares ordered X jobs from this implementation with the serial split, including each selected set and its syndrome. The two implementations share Section 3, but use different storage, update logic and row orders below the split. Their node counts need not agree.

| Implementation | Sector | Cap | Nodes | Closed | Nontrivial |
| --- | --- | ---: | ---: | ---: | ---: |
| Logical labels | X | 38 | 1,068,160,098 | 28 | 0 |
| Direct reduction | X | 38 | 973,696,305 | 28 | 0 |
| Logical labels | Z | 12 | 205,821 | 0 | 0 |
| Direct reduction | Z | 12 | 204,966 | 0 | 0 |

Here “closed” counts zero-syndrome nodes reached before any further extension. Every one reduced to a stabilizer. The counts are search diagnostics and do not count all stabilizers of bounded weight. As positive controls, at cap 14 the Z search returns a logical, and allowing only the third block at cap 40 recovers the displayed X layer. The third-block restriction is used only in this control.

The two exclusions and parity give $d_X\ge40$ and $d_Z\ge14$. The pair in Section 1 attains both. A nontrivial CSS Pauli has at least one nontrivial sector component, whose support lies in the Pauli support. Consequently the unrestricted distance is $\min(d_X,d_Z)=14$.
