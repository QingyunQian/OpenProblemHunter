# Linear additive excess for LABS parity networks

For [PC-90547](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90547) we prove

$$|S_N|+N-2\le C_N\le |S_N|+20N.$$

Thus the excess is linear and its normalized limsup is finite, in $[1,20]$. The constant is not optimized. The lower bound and the sum grouping are prior observations. The contribution here is an explicit way to **advance the sum while generating the next targets**, at bounded additive cost per advance, with only linearly many additional row additions for all setups and restorations combined.

The [QArena LABS description](https://qarena.ai/b/pnet) uses equal-index-sum pairs, and its direct baseline sweeps one sum and restores or searches for a transition. The [finite circuit by tjcolvin, QArena #89](https://qarena.ai/b/pnet/s/89) is already better at 64 than our uniform construction, 21466 versus 22458 CNOTs. We claim an asymptotic theorem only. The benchmark's more general Clifford allowance is unnecessary here. For the rank argument see [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3822) and the related [graphic synthesis work](https://arxiv.org/pdf/2509.10070).

## 1. Targets

Index the coordinates from zero. Each product from the square is constant, a pair with an integer midpoint, or four distinct indices $a<b<c<d$ with $a+d=b+c$. The converse follows by using the equal gaps $b-a=d-c$ or two equal consecutive steps for a pair. All coefficients are positive. Assign the pair to its endpoint sum and the quadruple to its outer sum. These assignments are unique.

Every target is even separately on each parity class. The pairs at gap two span that space, of dimension $N-2$. An even row first enlarging the historical span of even rows must come from two odd rows. This lowers the number of odd rows by one. Restoration of their count needs at least that many other operations producing odd rows, none of which are targets. This is the stated lower bound.

We handle sums $2\le c\le N-1$ directly. Reversing the **labels of the gate list**, with no actual permutation of the input, covers the remaining sums using $2\le c\le N-2$. The following formulas always refer to the direct orientation.

For sum $c$ put $r=\lfloor(c+1)/2\rfloor$ and $F_i=e_i+e_{c-i}$ for $0\le i<r$. Targets are the edge sums of a clique whose vertices have labels $F_i$, with one extra vertex labeled zero when $c$ is even. The edges incident to zero give exactly the required pair terms. Write $M_c$ for the number of edges, and $l_c=\lfloor c/2\rfloor$ for the number of edges in a spanning star.

## 2. Changing the star

At pivot $p$ keep $F_p$ in row $p$ and $F_i+F_p$ in all other rows $i<r$. The $l_c$ star targets are now present. If $c$ is odd, the pivot row itself is not counted. For any different ordinary pivot $q$, visit all remaining clique edges and finish at the same convention with pivot $q$ in

$$M_c-l_c+\begin{cases}1&c\ {\rm even}\\2&c\ {\rm odd}\end{cases}$$

row additions.

To see this, order the leaves apart from $q$, placing zero last if present and storing its edge in slot $p$. Introduce them one by one. Among processed leaves keep the most recent leaf $x$ joined to $p$, and all earlier leaves joined to $x$. For the next leaf $y$, add its row to the row for $x$ to get $x+y$, then add this to each earlier leaf's row. This produces each edge to $y$ once. The row for $y$ itself stays at $y+F_p$. Here leaf names in sums stand for their vectors.

For odd $c$ use the same step for the last leaf $q$. Rows $p,q$ then still hold $F_p,F_q+F_p$. Add $p$ to $q$, then $q$ to $p$, at cost two beyond the new edges. For even $c$ the last processed leaf was zero. Other processed rows are now the singleton vectors $F_i$. The same two updates on $p,q$ generate the new edge $F_q$ to zero and recreate the old connector. Add row $q$ into each other ordinary leaf to complete its new edge. Only the recreated connector is extra. Empty leaf lists cause no difficulty. Sum two has a single target and needs no pivot change.

## 3. Anchoring consecutive sums

Use a block $[s,t]$ with $s=\lfloor t/2\rfloor+1$. For now assume $t>s$, so $t<2s$. At sum $c$ let $m=\lfloor c/2\rfloor+1$, and put $P_j=e_j+e_{j+1}$. In addition to the left rows of §2 keep

* for $m\le j<t$, row $j$ equal to $P_j+P_s$ except row $s$ holds $P_s$ itself,
* row $t$ equal to $e_t$,
* for even $c$, the spare middle row $r$ equal to $P_r$.

These cover distinct slots, since $m\le s<t$. Call this configuration at any pivot the frame. Construct it from identity by first producing the $F_i$ with one addition each, then combining with the pivot. For even $c$ form the spare row before altering the right rows. Form $P_j$ in increasing order of $j$ and add $P_s$ to every other right difference. Denote this list by init. Its length is

$$2r-1+\mathbf1_{c\ {\rm even}}+2(t-m)-1\le 2t-2.$$

Start at $c=s$ with pivot 1 when there are two or more ordinary vertices, else 0. Use §2 to exit at pivot 0. In general the exit pivot for sum $c$ is $c-s$, which belongs to the left slots since $c<2s$.

**Advance from $c-1$ to $c$.** The old pivot is $p=c-1-s$. For every old left slot $i$, add right row $c-1-i$ into it. This is legal because its index lies from the old $m$ to $t-1$. The change in $F_i$ is $P_{c-1-i}$. For the pivot this is $P_s$, and for all other slots the change in their edge to the pivot is exactly $P_{c-1-i}+P_s$. Therefore all these rows are already the incoming star at the new sum.

* If $c=2r$, there were $r$ old slots. The former first right slot $r$ becomes the spare by adding row $s$ to it. Here $r<s$.
* If $c=2r-1$, there were $r-1$ old slots. The spare $P_{r-1}$ is the new innermost $F_{r-1}$. Add the updated pivot row to it.

In both cases the advance takes precisely $l_c+1$ additions and provides all $l_c$ incoming targets. Change the pivot to $c-s$ by §2. At the end of the block, reverse init for the final sum and pivot. This works because the final frame agrees slot by slot with that initialization. For a singleton block, necessarily $s=t=2$ in this partition, the single pair can just be made and undone. There are no ancillary rows, swaps, or free changes of basis.

## 4. Cost

Per orientation, start at $t=U$ where $U$ is $N-1$ or $N-2$. After each block replace $t$ by $\lfloor t/2\rfloor$ and stop below two. In a block of length $b=t-s+1$, subtract the number of targets. The two inits cost at most $4t-4$ together and give credit for $l_s=\lfloor s/2\rfloor$ first-star targets. Each later advance costs one extra. Pivot changes cost one extra per even and two per odd sum. The total excess is thus at most

$$4t-4-\lfloor s/2\rfloor+(b-1)+3b/2+1/2\ \le\ 15t/4+5b/2.$$

This also covers the singleton. Summing $t$ gives at most $2U$ and summing lengths at most $U$, proving the bound $10U$ per orientation. The sweeps individually start and finish at identity.

## Reproduction

Run `python3 counts.py` with assertions enabled in Python 3.12. The file sweep.py yields individual (target, source) pairs, simulates them on integer row masks, checks both indices, generates the target set independently by expanding the defining square, and checks inclusion and exact identity restoration. The driver checks every size 4 through 100 and compares the actual lengths with a separate formula for the overhead. Larger printed values are formula evaluations only. The first development run in the trace exposed a singleton-block indexing error, corrected before these tests. The final version also reduces the transition cost.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
