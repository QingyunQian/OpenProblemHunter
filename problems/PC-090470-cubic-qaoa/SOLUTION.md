# The depth-three fixed-angle guarantee for cubic MaxCut

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Solution of [PC-90470, proposed in #3694](https://github.com/OpenRSI-Foundation/physics-commons/issues/3694). This computer-assisted proof is subject to external review. The [tree certificate](TREE.md) supplies the continuous optimization step. The present document proves the uniform graph inequality.

## Statement

Let $C_G=\sum_{ab\in E}(I-Z_a Z_b)/2$ and $B_G=\sum_a X_a$. Apply $e^{-i\beta_j B_G}e^{-i\gamma_j C_G}$ in order $j=1,2,3$ to the all-plus state. Write $f_e(\theta)$ for the probability of cutting edge $e$ in the computational basis and $M(G)$ for the size of a maximum cut. Let $t(\theta)$ denote the central edge probability on the 30-vertex tree obtained by growing two children away from each endpoint through distance three. Use $v_j=2\beta_j$ as mixer coordinates throughout.

**Theorem.** There exists a global tree maximizer $\theta_*$ for which, simultaneously for every finite nonempty simple cubic graph,
$$
 \sum_{e\in E} f_e(\theta_*)\ \ge\
 t_* |E|-0.792\bigl(|E|-M(G)\bigr)\ \ge\ t_* M(G),
 \qquad 0.792398428763<t_*<0.792398428764.
$$
In particular the guarantee in the question holds. On any bipartite cubic graph of girth at least eight all the edge cones are trees and $M(G)=|E|$, giving equality. The statement concerns degree three and depth three. See [Wurtz and Love, §VII.A](https://arxiv.org/pdf/2010.11209#page=13), [Wurtz and Lykov, Table I](https://arxiv.org/pdf/2107.00677#page=5), and [Binkowski, Conjecture 2 and §V](https://arxiv.org/pdf/2609.27703v2) for context.

By [TREE.md](TREE.md), such a global maximum is attained at distance less than $5\cdot10^{-8}$ from the point $x_0$ given by the principal positive angles
$$
 \tan(\gamma_j/2)=(198727/928130,223733/530359,387967/766630)_j,\qquad
 \tan(v_j/2)=(279012/400099,460000/929461,33224/138357)_j.
$$
The coordinates for the distance are $(\gamma_1,\gamma_2,\gamma_3,v_1,v_2,v_3)$. The only auxiliary facts needed from [PROOF.md](PROOF.md) are its spin-history rules and rational stationary point check.

## Distributing the local losses

For each edge $e$ use its **cone**, consisting of the edges with an endpoint at distance at most two from the nearer endpoint of $e$, together with their vertices. The three cost layers commute within each layer. Conjugating a local observable backwards therefore grows the support by at most one step per layer. This cone completely determines $f_e$.

All cycles here are unoriented and simple. Write $A_j$ for the count of $j$-cycles through $e$ and $B_j$ for the count through just one endpoint of $e$ avoiding the other. Count only cycles visible in this cone. Also let $H_4$ count choices of an endpoint $u$, a neighbor $w$ of $u$ distinct from the other endpoint and a four-cycle through $w$ avoiding $u$. Write
$$
  R_e=d_4(B_4-A_4)+d_6(B_6-A_6)+h_4(H_4-2A_4).
$$
The constants $d_4,d_6,h_4$ are nonnegative. Every $j$-cycle for $j\le7$ through the central edge is fully visible. In particular $\sum_e A_j=jN_j$ for the total $N_j$ of such cycles in the graph. Each $B_j$ uses the one extra edge leaving a cycle vertex, so $\sum_e B_j\le jN_j$. For $H_4$, at each square vertex one can follow the extra edge and then choose at most two central edges. Thus $\sum_e H_4\le8N_4$, proving
$$
                          \sum_e R_e\le0.                    \tag{1}
$$

For a triangle or pentagon $P$, record its **type** by keeping its third neighbor at each vertex. These neighbors can be other polygon vertices or coincident outside vertices. The entire type is visible at every central edge lying on $P$ or meeting just one vertex of $P$, since all vertices of $P$ then have distance at most two from the central edge.

Assign a real amount $a(P,e)$ to each polygon edge and $b(P,u)$ to the third edge at each polygon vertex $u$ whose third neighbor is **outside** $P$. The amounts may be negative and depend on the type and the indicated position. Let $T(P)$ be a nonnegative upper bound on the sum of all these amounts on $P$. For a seven-cycle assign the nonnegative amount $d_7$ to each of its seven edges and put $T(P)=7d_7$. Define $L_e$ as the sum of the amounts assigned to $e$ from these three sizes of odd cycles. Define $J_e=\sum_{P\ni e}T(P)$ over these odd cycles **using** $e$.

The finite check below proves simultaneously
$$
 t_* - f_e(\theta_*)\le R_e+L_e,\qquad J_e\le 0.792.          \tag{2}
$$
These are the two local requirements. Take any maximum cut and let $U$ be its uncut edges. Every odd cycle in this argument uses at least one member of $U$. In particular
$$
 \sum_e(t_* - f_e(\theta_*))
 \le \sum_e L_e \le \sum_P T(P)
 \le \sum_{e\in U} J_e \le 0.792\, |U|.
$$
The first step uses (1), the third uses the nonnegativity of the totals. This proves the theorem from (2), without assuming independence of nearby cycles or bounding their overlaps crudely.

## Integer payment certificate

[payments.txt](payments.txt) gives all constants in units of $10^{-9}$. The entries D4, D6, H4, D7 are respectively $d_4,d_6,h_4,d_7$. For a polygon of length $k$ try all $2k$ cyclic orders, including reflections. Number the polygon vertices $0,\ldots,k-1$ in that order. Number new outside neighbors from $k$ in order of first appearance. Encode the list of third-neighbor numbers by letters starting with a for zero, and retain the lexicographically least word. Prefix the length to get the type. Among the minimizing orders use the least possible index for each distinguished vertex or edge. Edge index $j$ joins $j$ to $j+1$ modulo $k$.

Keys A and B followed by the type and the indicated index give $a$ and $b$, respectively. Key T followed by the type gives $T(P)$. For example a triangle with three distinct outside neighbors has type 3def. Its cap is 0.439994444. The file has 18 polygon types. The verifier checks the sign and total inequalities directly in integers at each occurrence. An optimization program was used to find the file. Neither the solver nor its convergence is needed in the proof.

## Exhaustion of the cones

A branch is a vertex adjacent to a root other than the other root. Let $t=0,1,2$ count common branches. List them first, then the $2-t$ branches belonging just to the first root, then those belonging just to the second. There are $4-t$ branches.

1. Choose a simple graph of edges among the branches using the remaining degrees. The neighbors at distance two are specified by a multiset of nonempty subsets of at most three branches. Each occurrence is one vertex, and each branch must use its remaining degree exactly. In skeleton.py first choose subsets of size two or three with repetition, then fill any unused capacity with singletons. Take least choices under branch permutations respecting or swapping the roots, first for the branch graph, then for the multiset under its stabilizer.
2. Each layer-two vertex attached to $r$ branches has capacity $3-r$. The remaining connections consist of direct pairs without repetition and new terminal stars on pairs or triples of layer-two vertices with repetition. A star is one layer-three vertex. Fill unused capacity with distinct private terminal vertices. Two adjacent vertices at distance three never need a connecting edge in the cone. These choices cover every possible rooted cone, including some instances without any required completion.
3. In cones.hpp a group is a bit mask of the incident layer-two vertices, with 256 added for a star. Keep sorted sequences under the induced permutations of layer-two vertices, including permutations of targets with equal branch sets. The lexicographically least sequence in any orbit has every prefix least. Indeed, if a sorted image of a prefix were smaller, the corresponding prefix of the full sorted image could only be smaller still or equal to it. The pruning is therefore exhaustive.

The check visits 123 skeletons and 930,449 final representatives. The supplementary program coverage.py independently counts all ordered middle layers by a recursion using one new vertex at a time. For each skeleton it also counts all labeled extensions by removing a layer-two vertex and specifying all of its direct edges and incident stars. The latter counts agree with the sums of orbit sizes from the full enumeration, see [coverage.log](coverage.log). Equal terminal neighborhoods are allowed on distinct vertices.

## Evaluating each cone

The implementation in allspin.hpp uses complex numbers in long double arithmetic. For a forward spin $z$ the backward spin is $p z$ where $p=\pm1$. A cost edge to $(w,q)$ has factor 1 for $p=q$, otherwise $\cos\gamma+i zw\sin\gamma$. A mixer transition to $(w,q)$ has factor $(1+zw\cos v)/2$ for $p=q$, otherwise $i zw\sin v/2$. Include $1/2$ at each site for the initial density matrix. A root ends with $z\cos v_3$ for $p=1$ or $iz\sin v_3$ otherwise. A nonroot must be diagonal at its last active cost, by cancellation of its later gates. These rules are obtained by multiplying a ket matrix element by the conjugate bra matrix element.

The routines branches and coeff carry out the following sums.

- Sum the two root histories of size 64 and the final diagonal spin of each branch, conditioning on the first two spin pairs of each branch (16 possibilities). A common branch enters once, with one interaction with each root. For each branch-to-branch edge insert its two cost factors.
- A layer-two vertex has eight possible histories. Its third spin pair is absent, and its second is diagonal. Insert its interactions with its incident branches. For a first mismatch put a factor $c=\cos\gamma_1$ on each free stub, the average interaction with a separate terminal. For agreement the stub has factor one. Precompute five sums at each vertex. Code 0 imposes no restriction. Codes 1 and 2 require mismatch, codes 3 and 4 require agreement. Odd codes include one factor of the first forward spin. The code tensor is formed by eliminating each branch together with all targets having it as their first parent. Other parent histories remain as parameters until eliminated.
- Correct the separate-terminal baseline for each group. Put $r=\sin\gamma_1/c$. For a direct pair the correction to 1 is $r^2$ on two mismatches, zero on two agreements, and $ir z_i z_j$ on opposite signs. For a star the correction is a sum of $-r^2 z_i z_j$ over all mismatched pairs of its members. These identities follow by division by the stub baselines and, for the star, averaging one common terminal spin. All odd powers vanish and stars have size at most three.
- Expand the product of 1 plus these corrections. The masks plus and minus record required agreements and mismatches. Inconsistent terms vanish. The mask odd records spin parity. This selects the base-five code per vertex. If $q$ imaginary corrections have been chosen, $q$ modulo two equals the parity of the odd mask on agreement vertices, because each such correction toggles exactly one agreement vertex and all other corrections toggle none. The recursion applies signs $-,+,-,+,\ldots$ on successive imaginary choices, and uses the real part for even $q$, the imaginary part for odd $q$. This gives precisely the real part after multiplication by $i^q$. With the final real spin correlation $z$ return $(1-z)/2$.

A separate direct statevector circuit simulation on 347 of the smaller cones provides an additional check. Its largest discrepancy was below $7\cdot10^{-18}$. The simulation is not used to infer correctness on untested instances.


## Error and comparison

Use the same floating point model as in [TREE.md](TREE.md), with $u_0=6\cdot10^{-20}$. All trigonometric inputs at $x_0$ come from the six rational half-angle pairs. The integer numerators and denominators in the circle formulas are exactly representable, and each ratio costs one division. In particular the mixer cosines in the transitions have magnitude below $0.61$ and $0<r<0.46$. Each elementary nonzero history factor has relative error below $20u_0$ including possible subtraction in the mixer. A complex multiplication costs at most $5u_0$ times the product of the input moduli, apart from harmless tiny underflow terms.

To keep cancellation out of the estimate, bound the sum of absolute expanded history terms. For a root it is
$$
 (1+|\sin v_1|)(1+|\sin v_2|)(|\cos v_3|+|\sin v_3|)<5.
$$
For a branch omit the final parenthesis, giving less than 3.5, and for a layer-two site use $1+|\sin v_1|<2$. These formulas follow by first summing over the spin signs for each fixed mismatch transition and then summing mismatch strings backwards. All edge phases have modulus one and all stub baselines are at most one. Thus the uncorrected absolute sum is below $5^2(3.5)^4 2^8<10^6$. At most eight groups can occur. Each increases the absolute majorant by at most $(1+r)^2<2.14$ for a direct pair or $1+3r^2$ for a star. Thus the final absolute sum is below $5\cdot10^8$.

For an explicit operation budget, propagate errors against the *absolute sum* at each node of the computation, using addition of majorants for sums and multiplication for products. In an expanded term there are at most 14 density factors, 22 mixer or final factors, $29+13+5=47$ ordinary cost factors, 16 stub factors and eight correction factors. Even charging 100 units per factor, including the arithmetic to form the factor and multiply it in, uses fewer than 12,000 units. The two root sums each have length 64, each branch uses a two-term and a 16-term sum, and each layer-two vertex an eight-term sum. The correction recursion has depth at most eight with at most four choices at each node. This uses fewer than 1,000 rounded additions on any expanded term, including partial sums. Repeated use of stored intermediates is already counted with multiplicity in the expanded terms. A conservative bound on the absolute error, including the last subtraction and comparison, is
$$
 5\cdot10^8\bigl((1+u_0)^{20000}-1\bigr)+10^{-12}<10^{-6}.
$$
Underflow may be allowed an absolute $10^{-100}$ per real operation. Even replacing every local factor by 2 and counting all $64^2 32^4 8^8 4^8$ unpruned history choices with the operation budget above leaves this additive contribution below $10^{-12}$.

For every nontree cone, certify-all.cpp checks
$$
 \widehat f_e(x_0)+R_e+L_e-0.792398428764>0.000015 .
$$
The smallest measured slack is above $0.00001999$. The shift from $x_0$ to the certified optimizer changes each probability by at most $69\cdot5\cdot10^{-8}$, by the local generator bounds in [PROOF.md](PROOF.md). Together with the numerical allowance and the upper bound on $t_*$ this proves the first inequality of (2). For a tree cone the two expectations agree identically and all charges vanish. The second inequality uses only integer arithmetic and the largest charge found was $0.791990006$. This completes the proof.

## Reproduction

Run [the angular checks](TREE.md#reproduction) and then the following commands in the same directory, with ordinary Python 3 and GCC on a CPU providing at least 64 significand bits in long double. Keep assertions enabled and the default nearest rounding mode.

~~~sh
python3 skeleton.py > skels 2> descriptions
g++ -O3 -std=c++17 -ffp-contract=off certify-all.cpp -o allcert
./allcert < skels > report
python3 coverage.py report skels
~~~

The [recorded graph run](allcert.log) includes timestamps. The first three columns of each numeric row are the skeleton index, number of representatives and number of labeled extensions. The comparison constants are in [payments.txt](payments.txt). The solver used to find them and the earlier restricted-family calculations may be omitted for verification.

