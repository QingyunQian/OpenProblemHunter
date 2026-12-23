# Sharp visibility decay for a sparsely inaccessible Ising record

**Qingyun Qian and Huai-Ming Yu**

We prove the conjecture in [Physics Commons PC-90422, proposal #3274](https://github.com/OpenRSI-Foundation/physics-commons/issues/3274). For the zero-field nearest-neighbor square Ising model on the odd torus of side $L$, fixed finite $`K>K_c`$, and $E$ uniform of size $\lfloor aL\rfloor$, $`a>0`$,

$$
-\frac1L\log\sum_y\sqrt{P_+(s_E=y)P_-(s_E=y)}
\ \xrightarrow{\mathbb P_E}\ \min\{a\kappa,2\tau\},
$$

where $`P_\pm`$ condition on the two strict majority signs,
$`m=(1-\sinh^{-4}(2K))^{1/8}`$, $`\kappa=-\frac12\log(1-m^2)`$ and $\tau=2K+\log\tanh K$. Logs are natural.

[Galicza and Pete](https://arxiv.org/abs/2406.09232) study sparse reconstruction. The [proposal discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/3274#issuecomment-7860247066) identifies the two candidate costs. We prove that no intermediate mixture does better. The key is to condition the **sampling** on cell counts before estimating the overlap. A global test of the sampled majority would lose information about where phases disagree.

## 1. Inputs and outline

Use the following standard square-lattice Ising facts.

* The plus magnetization is $m$ (Yang's formula as in the question). The plus-boundary center expectation $`m_R`$ on boxes of radius $R$ decreases to $m$. Every infinite-volume Gibbs law is a mixture of the plus and minus states by Aizenman–Higuchi, see [Coquille and Velenik](https://arxiv.org/abs/1003.6034).
* At the dual coupling $K'$ with $\tanh K'=e^{-2K}$ the infinite-volume correlation $`G(x)`$ has directional inverse length $`\xi(x)`$, a norm with $`\xi(e_1)=\tau`$. See [Messikh, (1) and Corollary 9](https://arxiv.org/pdf/math/0610636). On the axis the formula is $`\cosh\tau=\sinh(2K)+1/\sinh(2K)-1`$. Reflection and convexity give $`\xi(x)\ge\tau\|x\|_\infty`$. By the ferromagnetic correlation inequalities $`G(nx)\ge G(x)^n`$, hence $`G(x)\le e^{-\tau\|x\|_\infty}`$.
* We use the Edwards–Sokal coupling and the usual positive association, domain Markov property and boundary monotonicity of the two-state random-cluster model. In free squares of side $N$ at $p=1-e^{-2K}$ a crossing cluster has size at least $`(m-\delta)N^2`$ with probability tending to one for fixed $`\delta>0`$. This is [Couronné and Messikh, Lemma 10](https://arxiv.org/pdf/math/0303117). Its dual exponential-decay hypothesis holds by the preceding bound and the identification of free FK connectivity with spin correlation. The infinite FK density equals $m$ by wired coupling and equality of free and wired edge laws here. Indeed, free Ising limits agree with plus on every even local function by Aizenman–Higuchi, and the conditional bond law on a finite edge set only uses spin equalities.

Sections 2–4 prove the coarse estimates used for the **upper bound on visibility**. We give the details so the argument applies to every odd side and to all ordered temperatures, without a dyadic torus assumption. Sections 6–7 give the opposite inequality.

## 2. A contour bound with the axial constant

Write $w=e^{-2K}$. Disagreement edges on the dual torus have law proportional to $`w^{|F|}`$ on even subgraphs with zero mod-two homology. Removing the homology condition costs at most a factor four in upper bounds. Indeed under unrestricted even weights the expectations of all four homology characters are nonnegative. By high-temperature expansion each is a ratio of Ising partition functions with and without sign flips on the corresponding seams. Fourier inversion gives mass at least $1/4$ to zero.

Pair occupied ports at each dual vertex. At degree two use the forced pair, at degree four use a fixed noncrossing matching (for instance north with east, south with west). This splits edges into loops. A slight local separation makes the loops disjoint simple curves without crossing any primal site or changing spin parity. Use lattice vertices for all distance measurements.

Here are details of a useful exploration estimate. For a remaining graph $H$ let $`Z(H)`$ be its even weight sum. Following an occupied incoming port, query its preferred partner first, then other available ports in a fixed order until the first occupied one. This implements the pairing because an absent preferred partner leaves at most one occupied exit at an even vertex. Delete the queried vacant edges and the traversed edges from the unexplored graph. A marked initial directed edge is taken first and its tail port is kept as an occupied virtual exit until it is selected, closing that trail. Previously paired ports are unavailable. If a vertex is visited twice the second pair is forced. After completing a loop the rule on the remaining edges gives exactly the original other loops.

A specified exploratory segment starting at $u$, ending at $v$, using $l$ new occupied edges and removing a set $J$ of occupied and queried vacant edges has transfer weight

$$
 w^l Z(H\setminus J)/Z(H).
$$

The virtual exit counts no new edge. These factors telescope. For a complete list of marked loops their product gives the probability of that exact history, since the undetermined remainder is precisely an arbitrary even subgraph on the remaining edges. For a **partial** segment we only use the transfer weights for summation, without treating them as conditional probabilities.

With past history fixed, sum the transfers for a deterministic stopping rule and fixed endpoint $v$. This sum is bounded by the high-temperature two-point ratio $`G_H(u,v)`$ at $K'$, interpreted as one for coinciding endpoints. Indeed, add any even completion in $H\setminus J$ to the newly traversed edges. The resulting subgraph has odd set $\{u,v\}$ with multiplicities modulo two. The resulting sets for different stopped histories are disjoint because the queries and stopping decision are deterministic from the revealed bits and the fixed history. This argument includes a prescribed first edge, an early revisit to the tail, and the final selection of the virtual exit. It uses no independence of different segments. We may sum last segments first with uniform bounds.

For torus distance $`\|u-v\|_\infty=r<L/4`$ we may use $`G_H(u,v)\le 8r\,e^{-\tau r}`$. To see this directly, in the odd-set expansion follow a trail from $u$ until first hitting the boundary of the radius-$`r`$ square. An unused edge is available by parity until reaching $v$. After the prefix, the remaining odd-set sum divided by the corresponding even sum is at most one. All queried edges of the prefix lie in the square. Its even transfer ratio can only increase on restricting $H$ to this square. Indeed, adding back a deleted edge $ij$ multiplies the even sum by $`1+wG_{\rm before}(i,j)`$, increasing with the ambient edges by Griffiths' inequality. Now sum stopped prefixes per exit point in the restricted graph by the same disjoint-completion argument, and compare the free-square correlations to the infinite-plane ones. This proves the estimate also on arbitrary remaining subgraphs. On a planar free subgraph one can just use $`G_H(u,v)\le G(v-u)`$.

## 3. Small loops and a macroscopic sign field

Write $`D=\lceil(\log L)^4\rceil`$ and call loops of torus diameter at least $D$ large. Smaller loops are contractible. Erasing all smaller loops leaves a sign field $\sigma$ on primal sites with just the large disagreements. More precisely multiply the actual spin at each site by the parity sign of the number of small loop interiors containing it. Write $`f_D`$ for that parity sign, so $`s=\sigma f_D`$.

We need the following concentration statement for any fixed finite grid of macroscopic squares $Q$ (round boundaries to sites). Given $`\eta>0`$, except with probability decaying faster than $e^{-cL}$ for every fixed $c$,

$$
 \left|\sum_{i\in Q} (f_D(i)-m)\right|\le\eta |Q|\quad\text{for every cell}.
 \tag{1}
$$

First take the analogous sign $`f_R`$ with fixed large integer threshold $R$. It is a bounded local even spin function. One can inspect loops within distance $3R+3$ and ignore any that exit this window, since a loop of diameter below $R$ surrounding the site lies entirely inside. Its plus expectation tends to $m$ as $R$ grows. In a large plus-boundary box the spin equals the sign from all surrounding loops, using the edge graph dual to bonds incident on the box and constant plus outside. The even expansion on that graph is free (take a filled square of variable spins). For a surrounding loop of diameter in $`[d,2d)`$ choose a marked edge within distance $`O(d)`$ of the site. The trail reaches radius $\lfloor d/3\rfloor$ from the start. Sum that first segment over exit points and the closing remainder as in §2. A union bound gives $`O(d^3)e^{-c_Kd}`$, summable over dyadic $d\ge R$ uniformly in box size. Pass to the plus limit.

For fixed $R$ the expectation of $`f_R`$ deep in a box is uniformly close to its plus expectation for **any** spin boundary. Otherwise a subsequential local limit would contradict Aizenman–Higuchi and evenness. Choose this box size fixed. Color sites in each grid cell with a bounded number of colors so boxes of the same color are disjoint and nonadjacent. Conditional on their exterior these boxes are independent. Hoeffding's inequality, applied with an absolute deviation budget proportional to $`|Q|`$ per color, gives an $e^{-c L^2}$ bound for a fixed tolerance.

The change to $D$ is negligible on the required scale. A loop with diameter in $`[d,2d)`$ covers at most $C d^2$ sites. For $j$ distinct such loops the marked-edge estimate now gives

$$
 \Pr(\text{at least }j)\le4\binom{2L^2}{j}(C d^2 e^{-c_K d})^j .
$$

Use the first-exit and closing bound successively for a fixed ordered list of different marks, skipping histories where marks belong to the same loop. Give the dyadic scales $`R\le d<D`$ area budgets $`\epsilon L^2 c_0\sqrt{R/d}`$ with $`c_0`$ small enough that their sum is at most $\epsilon L^2$. Exceeding a budget needs at least $`j=\lceil c_1\epsilon L^2\sqrt{R/d}/d^2\rceil`$ loops. The logarithm of the combinatorial prefactor per loop is $`O_\epsilon(1+\log d)`$ and is absorbed for $R$ sufficiently large. The resulting exponents are at least a constant times $L^2/D^{3/2}$, superlinear in $L$. Choosing $\epsilon$ small for the fixed grid proves (1).

## 4. Geometry at surface cost

Mark each large loop, using one fixed directed version of a chosen edge, and walk in jumps stopped on reaching sup distance $`r=\lceil(\log L)^2\rceil`$ from the last stop, or on closing. Let $J$ count full jumps over all loops and let $H$ count loops. Each loop has at least $`D/(3r)`$ full jumps for large $L$, by diameter. Thus $H\le3rJ/D$. Write $b=Jr/L$. Section 2 gives, uniformly for $J\ge1$,

$$
 \Pr(J\text{ full jumps})\le 4\exp\{-(\tau-o(1))Jr\}.
 \tag{2}
$$

Indeed one can overcount with at most $`(C L^2)^{J+H}`$ choices for marks and endpoints, and at most $2^{J+H}$ arrangements of cuts into loops. Absorb polynomial factors and the $8r$ per full jump into $`o(Jr)`$, since $r/\log L\to\infty$. For closure at exactly a jump endpoint allow a zero-length last segment. Canonical marks need not be recognizable locally because the union bound only asks for the marked trajectories to occur.

Except for a tail of arbitrarily large exponential cost by choosing $B$ large, $b\le B$. For this range let $v$ be the smaller area fraction of the two signs of $\sigma$. We claim

$$
b\ge 4v-o(1). \tag{3}
$$

In a lifted loop connect successive marks by straight chords, including the last short step. Total sup length is at most $`(J+H)r=bL+o(L)`$. If any loops wind nontrivially, their integral windings sum to zero modulo two. The sum of their sup norms is at least two, so the length is at least $2L$. Otherwise every large loop has a closed planar lift. Its interior projects to the contractible disk on the torus. For each lift use coordinates $u=x+y$ and $v'=x-y$. A chord of sup length $l$ has total variation $2l$ in these two coordinates combined. Since the polygon closes, its two coordinate widths sum to at most its sup length. Each unrecorded excursion stays in a radius-$`r`$ square about a mark. Thus the original loop and its disk fit in a rotated rectangle whose two widths sum to at most the chord length plus $`O(r)`$, also allowing unit pixel rounding. The area in original coordinates is at most the square of this sum divided by eight. All sites outside these disks have one common sign. Therefore the smaller sign area is no larger than the sum of the disk areas, and
$`v\le(b+o(1))^2/8`$. Since $v\le1/2$ this implies (3).

For a fixed fine square grid of mesh $h=1/k$, we next approximate the sign field in area. Group consecutive jumps into runs of at most $\lfloor hL/r\rfloor$ full jumps plus a possible final part. Each run meets a bounded number of cells and there are $`O(B/h)+O(H)`$ runs. To avoid paying for a whole cell per short loop, remove all large loops with fewer than $\lfloor hL/r\rfloor$ full jumps before this cell count. They cannot wind for small $h$. By the preceding rectangle estimate their total disk area fraction is $`O(Bh)+o(1)`$, using maximum length times total length. For the remaining loops the number of runs is $`O(B/h)`$, so only their touched cells need be counted.

Consequently there are cell signs $`z_Q`$ such that

$$
\sum_Q \frac{|Q|}{L^2}|\bar s_Q-m z_Q|\le\gamma,\qquad
 b\ge4 v_z-\gamma, \tag{4}
$$

with $`v_z`$ the smaller fraction of cell signs weighted by cell area, and $\gamma$ arbitrarily small by first fixing $B$, then choosing $h,\eta$ sufficiently small in (1) and finally taking $L$ large. Indeed the area-weighted Hamming error between $\sigma$ and $z$ is $`O(Bh)+o(1)`$, and $`s=\sigma f_D`$. On either strict majority event let $u$ be the cell fraction opposite to that majority. Then $`u\le1/2+O_K(\gamma)`$, so $`b\ge4u-O_K(\gamma)`$. For each fixed sign pattern in that majority law its subprobability mass is at most

$$
 \exp\{-L(4\tau u-O_K(\gamma)-o(1))\}
 \tag{5}
$$

by (2), summing polynomially many jump counts. Assign configurations to one pattern by a fixed tie rule, discarding the exceptional submeasure of mass at most $e^{-CL}$ with $C$ arbitrarily large. Conditioning the Ising law on majority costs a factor two.

## 5. Quenched upper bound on the overlap

For a positive and negative pattern $z,z'$ with opposite-majority fractions $u,u'$, let $d$ denote their disagreement fraction. Then $d\ge1-u-u'$. In each cell let $`N_Q=|E\cap Q|`$. With probability tending to one, uniformly over this fixed finite grid,
$`N_Q/L=a|Q|/L^2+o(1)`$ by hypergeometric concentration. Condition on these counts. Sampling within each cell is uniform without replacement, independently across cells.

For a pair of submeasures of the sampled data, bound the overlap by Cauchy–Schwarz after weighting the first by

$$
W(y)=\exp\left(-\lambda\sum_{Q:z_Q\ne z'_Q} z_Q\sum_{i\in Q\cap E} y_i\right),\qquad \lambda=\operatorname{arctanh}m,
$$

and the second by its reciprocal. For any configuration of the first class, the conditional sampling expectation of $W$ is at most

$$
 \prod_{Q:z_Q\ne z'_Q}(\cosh\lambda-z_Q\bar s_Q\sinh\lambda)^{N_Q}.
$$

This is the elementary symmetric mean inequality for positive numbers in each cell. At $`\bar s_Q=mz_Q`$ the factor is $e^{-\kappa}$. Its logarithm is Lipschitz on $`[-1,1]`$ for fixed finite $K$. By (4) the expectation is at most $`\exp\{L(-a\kappa d+O_{a,K}(\gamma)+o(1))\}`$. The reciprocal obeys the same bound for the opposite pattern.

Integrate over each submeasure, keeping the mass factors (5). Markov's inequality permits the same bounds with an extra $e^{\gamma L}$ simultaneously for the finitely many pairs with conditional probability tending to one. Taking the geometric mean, the negative log overlap per side length is bounded below up to vanishing errors by

$$
 2\tau(u+u')+a\kappa\max(0,1-u-u')\ge\min(2\tau,a\kappa).
$$

The overlap of the sums is at most the sum of pair overlaps. Terms with an exceptional class cost at least $C/2$ in the exponent by Cauchy–Schwarz. Taking $C$ large and the errors arbitrarily small proves the required lower bound on the rate.

## 6. Supplying profiles for the converse

We need only constant profiles and vertical stripes. Fix a partition of the torus into a finite number of vertical bands, with prescribed signs either constant or switching at two specified vertical circles. Take a sufficiently fine fixed square grid resolving these rational boundaries. For any fixed small tolerance $`\delta>0`$ the event that all cell averages are within $\delta$ of their signed $m$ values has probability at least

$$
\exp[-L(c+o(1))],\qquad c=0\text{ or }2\tau,
$$

in the sense of a liminf lower bound. Here is a construction.

In the stripe case require a closed-primal-bond dual vertical winding in each of two disjoint narrow strips along the circles. In fact fixed widths, chosen after an exponent slack, suffice. On a torus, complement-dual FK edges have law within a fixed multiplicative factor of periodic dual FK at $p'=1-e^{-2K'}$. To see it, for primal open set $A$ the dimension of the cycle space is $`|A|-L^2+k(A)`$, with $k$ counting all components. Its null-homologous part has dimension $`k(A^*)-1`$ because face chains giving such boundaries are constant on components of the complementary dual graph, modulo the all-faces chain. Their difference is in $\{0,1,2\}$. Substituting in the bond weights using $`p'/(1-p')=2(1-p)/p`$ proves the bounded comparison.

Under dual FK, choose a fixed large spacing $s$ so that axial infinite-volume connectivity at distance $s$ is at least $`e^{-(\tau+\epsilon)s}`$ by §1. Choose a fixed surrounding free box large enough to give $`e^{-(\tau+2\epsilon)s}`$. Require consecutive marked points along a vertical circle to be connected within translates of that box, with the last fewer than $s$ edges directly open. These connections concatenate to a winding by lifting the boxes consecutively. Domain monotonicity and FKG give a cost at most $`2(\tau+2\epsilon)L+O(1)`$ in negative log for the two strips together. The comparison factor is constant. The event depends only on strip edges. Let $\epsilon$ decrease after the large-volume limit.

Inside each grid cell choose a square occupying all but a sufficiently small fixed area fraction and away from the strips. Conditional on the strip event, the increasing event of a cluster of density at least $m-\delta'$ in each such square holds with probability tending to one by free boundary domination and §1. Use only internal bonds to select one such connected set per cell. Opposite prescribed signs cannot be connected by open primal bonds across the two winding walls. Without strips use the same construction with all signs equal. Color all clusters meeting the selected sets as prescribed. This costs at most a factor two per cell.

For clarity, the remaining clusters need not be small. For any one cell the square of the total signed contribution of unassigned clusters in the cell has conditional expectation equal to the sum of the squares of their intersection sizes. One can instead **assign every remaining cluster with a macroscopic intersection** (larger than $\delta''$ times any cell size) its corresponding band sign, ignoring sites in the thin strips. Use the cell interiors outside both strips for this definition. There are at most a fixed number of such assignments, since the grid and $\delta''$ are fixed. They are compatible by the walls. The variance of the remaining signed sum in each interior is then at most $`\delta''|Q|^2`$. By Chebyshev and a union bound the signed means are at least $m-\delta$ with conditional probability bounded away from zero, choosing the small area losses, $\delta'$ and then $\delta''$ suitably. A signed mean above $m+\delta$ has unconditional probability $`e^{-\Omega(L^2)}`$ in any fixed cell. For this, color separated boxes as in §3 and use the uniform upper bound $`m_R`$ on the conditional signed center mean by plus-boundary domination. Subtracting these tails proves the profile claim.

## 7. Sparse marginals from a profile of surface probability

Choose a profile from §6 with strict macroscopic majority $b$ and cell labels $z$. Fix its margin before choosing a small tolerance. Denote the profile event by $F$ and its cost by $c$. For a fixed box radius $R$ let $`h_i`$ be the unconditioned Ising mean of spin $i$ given the exterior of its box. We have $`|h_i|\le m_R`$. In each cell,

$$
 \Pr\left(\left|\sum_{i\in Q}(s_i-h_i)\right|>\delta |Q|\right)\le e^{-\Omega(L^2)}.
$$

This follows by the separated-box coloring argument, with centered conditionally independent variables in each color. Intersect $F$ with these good events to obtain $F'$ at the same surface cost. On $F'$ the cell averages of $`z_Q h_i`$ are at least $m-2\delta$, so

$$
L^{-2}\sum_i |h_i-z_{Q(i)}m|\le 2(m_R-m)+2\delta .
$$

Except for $`o_{\mathbb P}(L)`$ sampled sites the radius-$`R`$ boxes about sampled centers are mutually nonadjacent. Indeed the expected number of sampled pairs within distance $2R+2$ is $`O_{a,R}(1)`$. Use disjoint boxes by retaining isolated centers and all additional centers as singletons, removing every center with a neighbor within $2R+2$ from the large-box list. For clarity, adjacent singleton centers can be treated **jointly** in their union, separated from the isolated boxes. Every prescribed pattern on these $`j=o_{\mathbb P}(L)`$ sites has conditional probability at least $`c_K^j`$ with $`c_K=1/(1+e^{8K})`$ by the single-spin conditional bound and the chain rule.

Let $`B_E`$ be the union of the isolated boxes and the exceptional singleton sites. Take the set of exterior configurations admitting some completion in $F'$. It has mass at least $`\Pr(F')`$, and **every** completion still has the required majority because $`|B_E|=O_{a,R}(L)`$ and the margin is of order $L^2$. On these exteriors, isolated center probabilities factor and have means $`h_i`$ fixed by the exterior. Write $`\nu_{z,E}`$ for the product law with means $`z_{Q(i)}m`$.

Here one must control the average error among sampled sites without conditioning on a rare pattern of observations. Under the law of the exterior **induced by conditioning on $`F'`$**, the expected summed absolute error on isolated centers, averaged over $E$, is at most

$$
 \lfloor aL\rfloor [2(m_R-m)+2\delta]
$$

by uniform inclusion and independence of $E$ from $F'$. Markov's inequality twice shows that, for any $`\zeta>0`$, by taking $R$ large and $\delta$ small the probability over $E$ can be made at least $1-\zeta$ that half or more of this conditional exterior law has summed error at most $\zeta L$. The unconditional mass of these good exteriors is at least $`\Pr(F')/2`$. For each such exterior the logarithms of all one-site probabilities are uniformly Lipschitz in the conditional mean on the finite-energy interval. Integrating, and using the factor two for majority conditioning, gives simultaneously for **all** patterns

$$
 P_b(s_E=y)\ \ge\ \Pr(F')\exp[-C_K\zeta L-o_{\mathbb P}(L)]\,\nu_{z,E}(y)
$$

on this good sampling event. The exterior projection argument ensures that the product estimate uses ordinary Gibbs conditionals, even when the profile itself is exponentially rare.

Use first the two constant profiles, with costs zero. Their product-law overlap is $`\exp(-\kappa |E|)`$. Next choose two stripes with a common starting circle and positive widths $1/2+\lambda$ and $1/2-\lambda$, for small fixed rational $`\lambda>0`$. They have opposite strict majorities, each costs $2\tau$, and only a fraction $2\lambda$ of sites has opposite labels. The fraction among sampled sites converges to the same value. The overlap lower bounds thus give upper rate bounds $a\kappa$ and $2\tau+2\lambda a\kappa$, up to arbitrarily small slack. For any prescribed exponent tolerance and sampling failure tolerance take $\lambda$ small, then $\zeta$ small, then choose $R,\delta$ and let $L$ grow. Since the failure tolerance was arbitrary, this proves convergence in probability and completes the proof.

## Reproducibility

The argument is analytic. **python3 -IB check.py** independently checks finite combinatorics on the odd $3\times3$ torus. It tests the homology-rank range on all bond sets, the even residual counting identity after a marked loop, and preservation of other loops. See [checks.txt](checks.txt). These tests are diagnostics and are not extrapolated to prove any limit.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
