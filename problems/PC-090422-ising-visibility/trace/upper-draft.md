# Sharp visibility decay for a sparsely inaccessible Ising record

**Qingyun Qian and Huai-Ming Yu**

We prove the conjecture in [Physics Commons PC-90422, proposal #3274](https://github.com/OpenRSI-Foundation/physics-commons/issues/3274). For the zero-field nearest-neighbor square Ising model on the odd torus of side $L$, fixed finite $K>K_c$, and $E$ uniform of size $\lfloor aL\rfloor$, $a>0$,
$$
-\frac1L\log\sum_y\sqrt{P_+(s_E=y)P_-(s_E=y)}
\ \xrightarrow{\mathbb P_E}\ \min\{a\kappa,2\tau\},
$$
where $P_\pm$ condition on the two strict majority signs,
$m=(1-\sinh^{-4}(2K))^{1/8}$, $\kappa=-\frac12\log(1-m^2)$ and $\tau=2K+\log\tanh K$. Logs are natural.

[Galicza and Pete](https://arxiv.org/abs/2406.09232) study sparse reconstruction. The [proposal discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/3274#issuecomment-7860247066) identifies the two candidate costs. We prove that no intermediate mixture does better. The key is to condition the **sampling** on cell counts before estimating the overlap. A global test of the sampled majority would lose information about where phases disagree.

## 1. Inputs and outline

Use the following standard square-lattice Ising facts.

* The plus magnetization is $m$ (Yang's formula as in the question). The plus-boundary center expectation $m_R$ on boxes of radius $R$ decreases to $m$. Every infinite-volume Gibbs law is a mixture of the plus and minus states by Aizenman–Higuchi, see [Coquille and Velenik](https://arxiv.org/abs/1003.6034).
* At the dual coupling $K'$ with $\tanh K'=e^{-2K}$ the infinite-volume correlation $G(x)$ has directional inverse length $\xi(x)$, a norm with $\xi(e_1)=\tau$. See [Messikh, (1) and Corollary 9](https://arxiv.org/pdf/math/0610636). On the axis the formula is $\cosh\tau=\sinh(2K)+1/\sinh(2K)-1$. Reflection and convexity give $\xi(x)\ge\tau\|x\|_\infty$. By the ferromagnetic correlation inequalities $G(nx)\ge G(x)^n$, hence $G(x)\le e^{-\tau\|x\|_\infty}$.
* We use the Edwards–Sokal coupling and the usual positive association, domain Markov property and boundary monotonicity of the two-state random-cluster model. In free squares of side $N$ at $p=1-e^{-2K}$ a crossing cluster has size at least $(m-\delta)N^2$ with probability tending to one for fixed $\delta>0$. This is [Couronné and Messikh, Lemma 10](https://arxiv.org/pdf/math/0303117). Its dual exponential-decay hypothesis holds by the preceding bound and the identification of free FK connectivity with spin correlation. The infinite FK density equals $m$ by wired coupling and equality of free and wired edge laws here. Indeed, free Ising limits agree with plus on every even local function by Aizenman–Higuchi, and the conditional bond law on a finite edge set only uses spin equalities.

Sections 2–4 prove the coarse estimates used for the **upper bound on visibility**. We give the details so the argument applies to every odd side and to all ordered temperatures, without a dyadic torus assumption. Sections 6–7 give the opposite inequality.

## 2. A contour bound with the axial constant

Write $w=e^{-2K}$. Disagreement edges on the dual torus have law proportional to $w^{|F|}$ on even subgraphs with zero mod-two homology. Removing the homology condition costs at most a factor four in upper bounds. Indeed under unrestricted even weights the expectations of all four homology characters are nonnegative. By high-temperature expansion each is a ratio of Ising partition functions with and without sign flips on the corresponding seams. Fourier inversion gives mass at least $1/4$ to zero.

Pair occupied ports at each dual vertex. At degree two use the forced pair, at degree four use a fixed noncrossing matching (for instance north with east, south with west). This splits edges into loops. A slight local separation makes the loops disjoint simple curves without crossing any primal site or changing spin parity. Use lattice vertices for all distance measurements.

Here are details of a useful exploration estimate. For a remaining graph $H$ let $Z(H)$ be its even weight sum. Following an occupied incoming port, query its preferred partner first, then other available ports in a fixed order until the first occupied one. This implements the pairing because an absent preferred partner leaves at most one occupied exit at an even vertex. Delete the queried vacant edges and the traversed edges from the unexplored graph. A marked initial directed edge is taken first and its tail port is kept as an occupied virtual exit until it is selected, closing that trail. Previously paired ports are unavailable. If a vertex is visited twice the second pair is forced. After completing a loop the rule on the remaining edges gives exactly the original other loops.

A specified exploratory segment starting at $u$, ending at $v$, using $l$ new occupied edges and removing a set $J$ of occupied and queried vacant edges has transfer weight
$$
 w^l Z(H\setminus J)/Z(H).
$$
The virtual exit counts no new edge. These factors telescope. For a complete list of marked loops their product gives the probability of that exact history, since the undetermined remainder is precisely an arbitrary even subgraph on the remaining edges. For a **partial** segment we only use the transfer weights for summation, without treating them as conditional probabilities.

With past history fixed, sum the transfers for a deterministic stopping rule and fixed endpoint $v$. This sum is bounded by the high-temperature two-point ratio $G_H(u,v)$ at $K'$, interpreted as one for coinciding endpoints. Indeed, add any even completion in $H\setminus J$ to the newly traversed edges. The resulting subgraph has odd set $\{u,v\}$ with multiplicities modulo two. The resulting sets for different stopped histories are disjoint because the queries and stopping decision are deterministic from the revealed bits and the fixed history. This argument includes a prescribed first edge, an early revisit to the tail, and the final selection of the virtual exit. It uses no independence of different segments. We may sum last segments first with uniform bounds.

For torus distance $\|u-v\|_\infty=r<L/4$ we may use $G_H(u,v)\le 8r\,e^{-\tau r}$. To see this directly, in the odd-set expansion follow a trail from $u$ until first hitting the boundary of the radius-$r$ square. An unused edge is available by parity until reaching $v$. After the prefix, the remaining odd-set sum divided by the corresponding even sum is at most one. All queried edges of the prefix lie in the square. Its even transfer ratio can only increase on restricting $H$ to this square. Indeed, adding back a deleted edge $ij$ multiplies the even sum by $1+wG_{\rm before}(i,j)$, increasing with the ambient edges by Griffiths' inequality. Now sum stopped prefixes per exit point in the restricted graph by the same disjoint-completion argument, and compare the free-square correlations to the infinite-plane ones. This proves the estimate also on arbitrary remaining subgraphs. On a planar free subgraph one can just use $G_H(u,v)\le G(v-u)$.

## 3. Small loops and a macroscopic sign field

Write $D=\lceil(\log L)^4\rceil$ and call loops of torus diameter at least $D$ large. Smaller loops are contractible. Erasing all smaller loops leaves a sign field $\sigma$ on primal sites with just the large disagreements. More precisely multiply the actual spin at each site by the parity sign of the number of small loop interiors containing it. Write $f_D$ for that parity sign, so $s=\sigma f_D$.

We need the following concentration statement for any fixed finite grid of macroscopic squares $Q$ (round boundaries to sites). Given $\eta>0$, except with probability decaying faster than $e^{-cL}$ for every fixed $c$,
$$
 \left|\sum_{i\in Q} (f_D(i)-m)\right|\le\eta |Q|\quad\text{for every cell}.
 \tag{1}
$$

First take the analogous sign $f_R$ with fixed large integer threshold $R$. It is a bounded local even spin function. One can inspect loops within distance $3R+3$ and ignore any that exit this window, since a loop of diameter below $R$ surrounding the site lies entirely inside. Its plus expectation tends to $m$ as $R$ grows. In a large plus-boundary box the spin equals the sign from all surrounding loops, using the edge graph dual to bonds incident on the box and constant plus outside. The even expansion on that graph is free (take a filled square of variable spins). For a surrounding loop of diameter in $[d,2d)$ choose a marked edge within distance $O(d)$ of the site. The trail reaches radius $\lfloor d/3\rfloor$ from the start. Sum that first segment over exit points and the closing remainder as in §2. A union bound gives $O(d^3)e^{-c_Kd}$, summable over dyadic $d\ge R$ uniformly in box size. Pass to the plus limit.

For fixed $R$ the expectation of $f_R$ deep in a box is uniformly close to its plus expectation for **any** spin boundary. Otherwise a subsequential local limit would contradict Aizenman–Higuchi and evenness. Choose this box size fixed. Color sites in each grid cell with a bounded number of colors so boxes of the same color are disjoint and nonadjacent. Conditional on their exterior these boxes are independent. Hoeffding's inequality, applied with an absolute deviation budget proportional to $|Q|$ per color, gives an $e^{-c L^2}$ bound for a fixed tolerance.

The change to $D$ is negligible on the required scale. A loop with diameter in $[d,2d)$ covers at most $C d^2$ sites. For $j$ distinct such loops the marked-edge estimate now gives
$$
 \Pr(\text{at least }j)\le4\binom{2L^2}{j}(C d^2 e^{-c_K d})^j .
$$
Use the first-exit and closing bound successively for a fixed ordered list of different marks, skipping histories where marks belong to the same loop. Give the dyadic scales $R\le d<D$ area budgets $\epsilon L^2 c_0\sqrt{R/d}$ with $c_0$ small enough that their sum is at most $\epsilon L^2$. Exceeding a budget needs at least $j=\lceil c_1\epsilon L^2\sqrt{R/d}/d^2\rceil$ loops. The logarithm of the combinatorial prefactor per loop is $O_\epsilon(1+\log d)$ and is absorbed for $R$ sufficiently large. The resulting exponents are at least a constant times $L^2/D^{3/2}$, superlinear in $L$. Choosing $\epsilon$ small for the fixed grid proves (1).
