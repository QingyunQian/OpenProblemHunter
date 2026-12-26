# Every bipartite process-matrix correlation is a finite boxworld correlation

**Answer to PC-13369.** Yes. If the quantum output dimensions are $d_A,d_B$, take box outgoing alphabets of sizes $d_A^2,d_B^2$. The construction uses deterministic local operations, singleton primed inputs and no postselection. It applies to arbitrary instruments, including operations that preserve quantum coherence.

I use the index conventions and the necessary and sufficient tests of [Bavaresco et al., (33), (A87)–(A93)](https://arxiv.org/pdf/2411.00951#page=25). Sections 1–2 prove the answer independently of the further results. Sections 3–4 give an observable linear feasibility test and a sharp binary GYNI bound when **both primed output cardinalities** are bounded by $D$. No bound on other internal cardinalities is imposed in that optimization.

## 1. An array of auxiliary quantum instruments

Write $q(M,N)$ for the process pairing of two CP maps, linear in each, nonnegative on CP pairs and equal to one on channel pairs. This convention absorbs any Choi transposes into the pairing. Let $M_{a|x}, N_{b|y}$ be the given instruments.

Two elementary facts will be useful.

* If $\Delta,\Gamma$ are Hermiticity-preserving with zero output partial trace of their Choi matrices, $q(\Delta,\Gamma)=0$. Perturb full-rank depolarizing channels independently in these directions by sufficiently small real parameters and compare the mixed coefficient of the constant normalization.
* On a $d$-dimensional output the $d^2$ unitary conjugations by the shifts and phases $X^i Z^j$ average to $\mathcal D(\rho)=\mathrm{Tr}(\rho)I/d$. Averaging phases removes off-diagonals and shifts average the diagonal.

For Alice let $r,k$ belong to $\mathbb Z_{d_A}^2$ and define
\[
 C_{a r|x k}=\frac{1}{d_A^2}\,\mathcal U_{r-k}\circ M_{a|x}.
\]
Here $\mathcal U_{0}$ is the identity. Define $F_{b s|y l}$ at Bob in the same way. For fixed $x,k$ this is an instrument with **total channel $\mathcal D_A$ independent of both indices**, since summing $a$ before twirling gives a trace preserving map. For fixed $a,r,x$, changing $k$ changes the CP map by a trace-annihilating map. Both statements hold at Bob as well.

## 2. The finite process and the local wires

Take $I_A=x$, $O_A=(a,r)$, $O'_A=k$, $I'_A$ a singleton, and similarly $I_B=y$, $O_B=(b,s)$, $O'_B=l$. The use of $x,y$ as indices here means internal alphabets that are copies of the settings. Form the array
\[
 W_{ar,bs\mid xk,yl}=q(C_{ar|xk},F_{bs|yl}).
 \tag{1}
\]

For clarity the reduce-and-replace operation on any set of indices is simply uniform averaging there, broadcast back over those indices. We check every condition.

* (A87)–(A88). Entries are nonnegative. For each $x,k,y,l$ they sum to one over $a,r,b,s$. Thus the entry sum is $|I_A||O'_A||I_B||O'_B|$.
* (A92)–(A93). Summing out $O_A$ gives $q(\mathcal D_A,F_{bs|yl})$, independent of $x$. The other marginal is independent of $y$.
* (A89)–(A90). The same Alice sum is independent of $l$ too. Indeed $q(\mathcal D_A,\Gamma)=0$ for every trace-annihilating direction $\Gamma$, by perturbing just the second channel. Thus averaging over all Alice indices gives a tensor unchanged by averaging $O'_B$. The reverse holds as well.
* (A91). All rectangular mixed differences in $k,l$ vanish by the first fact in Section 1. Averaging the two comparison indices gives precisely $W={}_{O'_A}W+{}_{O'_B}W-{}_{O'_AO'_B}W$.

These are process constraints before choosing the local wires. In particular normalization for only the selected settings would not have been sufficient.

On external setting $x_0$ put $I_A=x_0$. On response $(a,r)$ report $a$ and send $k=r$. This is a deterministic local operation in (33). It selects the incoming box input independently of the incoming response and then processes that response locally. Bob uses $I_B=y_0$ and $l=s$ and reports $b$. The contraction is
\[
 \sum_{r,s}W_{ar,bs\mid x_0 r,y_0 s}
 =\sum_{r,s}\frac{q(M_{a|x_0},N_{b|y_0})}{d_A^2d_B^2}
 =p(a,b|x_0,y_0).
\]
Every tag is used. This proves the claimed containment, also for $d_A=1$ or $d_B=1$. The simulation depends on the given finite instruments and proves a statement about observable correlations.

## 3. An exact test using only observable-sized tables

Fix an integer $D\ge2$. For an observed conditional distribution $P$, membership with $|O'_A|,|O'_B|\le D$ and arbitrary other finite sizes is equivalent to existence of normalized nonnegative tables $U,V,N$ on the observed alphabets with
\[
 \begin{gathered}
 P=U+V-N,\qquad N\ \text{nonsignaling},\\
 U_A=N_A,\quad V_B=N_B,\qquad
 P\le D U,\quad P\le D V,\quad P\le D N .
 \tag{2}
 \end{gathered}
\]
Subscripts $A,B$ on tables mean outcome marginals. In particular $U$ cannot signal from Bob to Alice and $V$ cannot signal from Alice to Bob.

**Necessity.** In the given realization replace the process successively by its $O'_B$, $O'_A$, and joint averages to get $U,V,N$. These are valid processes by the commuting average tests. The affine identity and the one-way and nonsignaling properties are the reduction of [Bavaresco et al., Appendix A.6 and (B3)–(B4)](https://arxiv.org/pdf/2411.00951#page=26). To make the marginal equalities explicit, after summing Bob's local outcome on the $O'_B$-averaged process, the remaining local input choice is a stochastic function of $I'_B$ alone by (33). Averaging over $O_B$ eliminates dependence on $I_B$ by (A93), so this input choice sums out. This leaves the sum over Bob indices, unchanged by $O'_A$ averaging by (A90) with Bob averaged. Hence $U_A=N_A$ independently of Bob's setting. Interchange the roles for the other equality.

The first two inequalities follow entrywise before contraction by averaging a nonnegative tensor along one index. For the joint average fix all indices except $k,l$ and write the nonnegative array as $h(k)+j(l)$ by (A91). Shift a constant between the summands so both are nonnegative (make $\min h=0$). Each is at most $D$ times its own average, whence their sum is at most $D$ times the joint average. Contracting with the same nonnegative local tensors preserves the inequalities.

**Sufficiency.** Use the alphabets and wires of Section 2 with tags $1,\ldots,D$ on both sides. Set $g_{rk}=1$ for $r=k$ and $-1/(D-1)$ otherwise. At the entry $a,b|x,y$ put
\[
 W_{ar,bs\mid xk,yl}=D^{-2}\big[N+g_{rk}(U-N)+g_{sl}(V-N)\big]. \tag{3}
\]
The four possible brackets are $P,(DU-P)/(D-1),(DV-P)/(D-1),(DN-P)/(D-1)$, all nonnegative. The mixed difference vanishes. Summing over $a,r$ gives $N_B(b|y)/D$ because the first tag term averages to zero and $V_B=N_B$. The other sum is $N_A(a|x)/D$. These marginals verify all remaining process constraints just as for (1). The diagonal wires return $P$ exactly.

For unbounded finite alphabets one may use (2) with the three inequalities replaced by the requirement that all three tables be strictly positive on the support of $P$. Indeed finitely many positive denominators suffice for a common integer $D$. This can be tested by maximizing a common lower bound there.

## 4. Sharp binary GYNI score

Take uniform independent bits $x,y$ and score the joint event $a=y,b=x$. Let $G$ denote its probability. The one-way bounds give $G(U),G(V)\le1/2$. By (2),
\[
 G(P)\le1-G(N)\le1-G(P)/D .
\]
Equality at $D/(D+1)$ is achievable. Put $e=1/(D+1)$, index columns by the two error bits $(a\oplus y,b\oplus x)$, and use the same table at each setting pair.

| | 00 | 01 | 10 | 11 |
|---|---:|---:|---:|---:|
| $P$ | $1-e$ | 0 | 0 | $e$ |
| $U$ | $1/2$ | 0 | $1/2-e$ | $e$ |
| $V$ | $1/2$ | $1/2-e$ | 0 | $e$ |
| $N$ | $e$ | $1/2-e$ | $1/2-e$ | $e$ |

Both marginals of $N$ are uniform. Direct substitution gives (2). Thus the supremum over finite internals is one and is not attained. The union over finite sizes is not closed. This conclusion concerns varying internal sizes, distinct from any fixed-cardinality polytope question. In particular the sharp bound here uses a common **upper** bound on the two outgoing cardinalities, not their minimum.
