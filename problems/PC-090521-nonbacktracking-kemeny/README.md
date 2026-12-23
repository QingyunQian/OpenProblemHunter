# PC-90521 · Exact nonbacktracking Kemeny maxima at every fixed cycle rank

[Proposal #3851](https://github.com/OpenRSI-Foundation/physics-commons/issues/3851) · [Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90521)

We give a uniform **finite formula** for every rank $r\ge4$ and every admissible order $n$, including all equality classes. At each fixed rank it uses a bounded number of arithmetic operations independent of $n$ (bit lengths still grow). It can instead be compiled once into a residue-and-interval table, with no optimization left on receiving $n$. In particular the number of winning isomorphism classes is bounded in terms of $r$ alone. We evaluate rank four explicitly in [the classification](rank-four.md), including ties, small orders and the switch back at **526 edges**.

For context, [Li, Sun and Yang, §6 and Lemma 2.1](https://arxiv.org/pdf/2612.12817v1) give the fixed-rank problem and characteristic-polynomial identity. The [Omega Institute rank-three result](https://the-omega-institute.github.io/trureturing-mdbook/Problems/li-sun-yang-2026-nonbacktracking-kemeny.html) already uses core suppression and a homogeneous edge-length quadratic. We credit that reduction and give a derivation for clarity. The new ingredient here is a uniform strong concavity estimate for **all** cores, which confines every integer winner to a bounded neighborhood of an explicitly computable affine center. No bound on the order or guessing of a winning graph family is needed.

**Growing rank.** A separate [electrical identity and sharp asymptotic](resistance.md) give $`B_r(n)\sim mr/4`$ when $r\to\infty$ and $`r=o(n)`$. The upper bound uses a tree connecting sampled terminals. Chains of cycles attain the leading coefficient. [Exact checks](verification_output.txt) compare the identity with every entry of the score matrices through rank four.

## 1. Objects in the formula

Put $m=n+r-1$. Form the following finite list depending only on $r$.

1. For $1\le v\le2r-2$ take all connected undirected multigraphs on $v$ vertices with $k=v+r-1$ edges and minimum degree at least three. Allow loops (count twice in degrees) and parallel edges. Use one representative of each isomorphism class. Write $E$ for the ordered list of edge instances.
2. Use lower lengths $`L_i=3`$ on loops. For each nonloop class with the same unordered endpoints designate one edge with $`L_i=1`$ and give all others $`L_i=2`$. Write $`s=\sum L_i`$. Ignore this core at $`m<s`$.
3. Double every edge into mutually reversing arcs, including two distinct arcs per loop. The $2k$ by $2k$ matrix $P$ sends an arc ending at $b$ uniformly to every arc out of $b$ other than its reverse. Set $J$ equal to the matrix with all entries $`1/(2k)`$, $`Z=(I-P+J)^{-1}`$ and $H=PZ=Z-I+J$. Define the rational symmetric $k$ by $k$ matrix

$$
Q_{ij}=\sum_{a\in i,\ b\in j}\left[1+\frac{H_{aa}+H_{bb}-H_{ab}-H_{ba}-{\bf1}_{a=b}}{2}\right],
$$

where each arc index ranges over both orientations of its edge.

The list is exhaustive. Suppressing all degree-two chains leaves precisely such a core by $`\sum(d-2)=2r-2`$. A closed degree-two component is impossible. Suppression is canonical even for a path returning to a single branch vertex. Conversely giving each edge length $`x_i\ge L_i`$ integral and $`\sum x_i=m`$ produces a connected simple graph by subdividing with fresh internal vertices. Its order is $v+m-k=n$. Relabeling the parallel instances places the possible length-one edge in the designated slot. The length-labeled core determines the graph up to isomorphism and is recovered from it up to the same permutations.

The arc chain is doubly stochastic by the local rule. It is irreducible since it is the embedded chain on entries to the directed paths of a simple allowed subdivision, for which irreducibility is standard (and part of the question). This also ensures that $Z$ exists.

## 2. Finite formula and equality rule

When $m=s$, keep just $x=L$. Otherwise, for each nonempty subset $S$ of the edge indices solve for $t,\mu$ by

$$
t_i=L_i\ (i\notin S),\qquad (Qt)_i=\mu\ (i\in S),\qquad \sum t_i=m. \tag{1}
$$

Keep solutions with $t\ge L$ and $Qt\le\mu\mathbf1$. These systems are nonsingular, their solutions are affine rational functions of $m$, and at least one passes. All passing systems give the same $t$, as shown below.

For each passing center use

$$
R=\left\lceil k\sqrt{3\max_{ij}|Q_{ij}|}\right\rceil+1,\qquad
x_i=\lfloor t_i\rfloor+e_i,\qquad e_i\in\{-R,\ldots,R\}. \tag{2}
$$

Keep $x\ge L$ with sum $m$. Over the resulting rank-dependent finite list $`\mathcal T_r(m)`$ the answer is

$$
\boxed{\displaystyle B_r(n)=\frac{\max_{(E,x)\in\mathcal T_r(m)}x^\top Q_E x}{2m}-\frac12.} \tag{3}
$$

**All equality graphs** are obtained by subdividing precisely those entries attaining this largest numerator. To return one of each class, use the lexicographically least sorted sequence of triples (smaller endpoint, larger endpoint, length) under degree-preserving core automorphisms, discarding repeated keys. Across different unlabeled cores no identification is needed. Feasible orders have a nonempty list by the existence in the question and the proof below.

Here is an alternative tabulation with no maximum or length search at evaluation time. Take a common denominator of the affine slopes in (1) across the finite core and subset list. On each residue modulo it, each floor in (2) is affine. For each fixed choice of offsets, feasibility is a set of linear tests in $m$ and the numerator is a quadratic polynomial. Include the singletons $m=s$. Split at all feasibility endpoints and all real roots of pairwise polynomial differences, isolating ties at integers. Identically equal polynomials retain both entries. Keep the leaders on each resulting cell by testing one member. To preselect canonical representatives also split at equalities between affine lengths. This constructs the entire table using only $r$. In particular $`2m(B_r(n)+1/2)`$ is eventually a quadratic quasipolynomial, with eventually affine length templates on each residue. Evaluation avoids enumerating all subdivisions at the requested order. The dependence on rank can be large.

## 3. Score identity

Let $l$ repeat each $`x_i`$ on both its arcs, $`T=\sum l_a=2m`$, $u=2k$, and $\pi=\mathbf1^\top/u$. For the directed-edge transition matrix $`P_G`$ of the subdivision,

$$
D(z)=\det(I-zP_G)=\det(I-\operatorname{diag}(z^{l_a})P).
$$

Keep the first state of each directed path and eliminate its deterministic interior. The interior block is unit triangular and substitution supplies one $z$ per traversed edge. This argument includes both orientations of loops.

Set $w=1-z$, $`A=\operatorname{diag}(l)H`$, $`C=\operatorname{diag}(\binom{l_a}2)H`$. Multiplying the small matrix on the right by $Z$ gives $`I-J+wA-w^2C+O(w^3)`$. Write $`U=I+wA-w^2C+O(w^3)`$, so the determinant after multiplication equals
$`\det U(1-\pi U^{-1}\mathbf1)`$. Since $H\mathbf1=\mathbf1$, the coefficients of $w,w^2$ are

$$
T/u,\qquad (T\operatorname{tr}A-l^\top H l-\textstyle\sum_a\binom{l_a}2)/u.
$$

Factoring $`D(z)=(1-z)\prod_{j>1}(1-z\lambda_j)`$ shows their ratio (second over first) is $`\sum_{j>1}\lambda_j/(1-\lambda_j)=K-(T-1)`$. Therefore

$$
T(K+1/2)=T^2+T\operatorname{tr}A-l^\top(H+I/2)l=x^\top Qx.
$$

This calculation does not require diagonalizability.

## 4. Strong concavity and the bounded list

For every real $z$ on edges of sum zero,

$$
-z^\top Qz\ \ge\ \tfrac13\|z\|_2^2. \tag{4}
$$

To prove it, let $l$ now denote $z$ repeated on arcs and put $f=Zl$. Then $Jf=0$, $`l=(I-P)f`$, and the score quadratic on the zero-sum plane gives

$$
-z^\top Qz=l^\top(Z-I/2)l=\tfrac12(\|f\|^2-\|Pf\|^2).
$$

Write $f=a+b$ where $a$ is constant on each outgoing star, and $b$ sums to zero on each. Then $Pa$ is the corresponding head function, so $`\|Pa\|=\|a\|`$ and $`(I-P)a`$ is antisymmetric under reversal. Also $`(Pb)_e=-b_{\bar e}/(d(\mathrm{head}(e))-1)`$, orthogonal to $Pa$, with $`\|Pb\|\le\|b\|/2`$. Thus the last expression is at least $`3\|b\|^2/8`$. Project $`l=(I-P)f`$ onto the reversal-symmetric space. The $a$ term vanishes and $`\|l\|\le 3\|b\|/2`$. Since $`\|l\|^2=2\|z\|^2`$, (4) follows.

Consequently the compact real lower-bounded simplex has a unique maximizer. For $`m>s`$, transferring infinitesimal mass between free coordinates equates their gradients. Moving from a free to a bound coordinate gives the remaining one-sided test in (1). Conversely these tests imply $`(Qt)^\top(x-t)\le0`$ for any feasible $x$. Equation (4) proves sufficiency and uniqueness, as well as nonsingularity of (1) by applying it to the difference of two solutions on the same face.

Round all free entries down and restore the missing integer total by adding one on that many distinct free coordinates. This gives $x^0$ with each change at most one, no changes off $S$ and zero linear term. Thus its loss from the real maximum is at most $`k^2\max|Q_{ij}|`$. Every feasible $x$ has loss at least $`\|x-t\|^2/3`$ by (4) and the one-sided test. All integer winners on the core must therefore lie in (2). Together with §1 and §3 this proves the formula and both directions of equality.

## Reproduction

Use standard-library Python 3.11 or later without disabling assertions.

* `python3 all_ranks.py 33 4` evaluates (3) at $`(n,r)=(33,4)`$, returning both ties. The implementation tightens (2) with the actual rounded loss in place of its worst-case bound and prunes by Cauchy–Schwarz. Ordering parallel lengths loses no classes.
* `python3 validate4.py` verifies [the rank-four classification](rank-four.md), including the infinite tail, producing [check4.txt](check4.txt).
* `python3 independent.py` solves first-hitting equations on actual subdivided graphs, using each oriented target in turn. See [direct.txt](direct.txt).
* `python3 compare.py` checks the general evaluator on small and very large orders, including rank-three reference values and rank-four transitions. See [demo.txt](demo.txt).

All reported scores use rational arithmetic. Formula (3) is proved independently of the computation for rank four.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
