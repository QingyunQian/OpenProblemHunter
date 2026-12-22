# PC-90528 · At least 170 Pauli settings for strength four on 100 sites

We prove the following chain for ternary covering arrays.

$$\mathrm{CAN}(2,98,3)\ge18,\qquad \mathrm{CAN}(3,99,3)\ge55,\qquad
\boxed{\phi_4(100)=\mathrm{CAN}(4,100,3)\ge170}.$$

This improves 165 in [#4691](https://github.com/OpenRSI-Foundation/physics-commons/issues/4691), following 162 in [#4686](https://github.com/OpenRSI-Foundation/physics-commons/issues/4686) and 159 in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3721). The new ingredient compares how often a marked permutation must change columns under a central swap with how often two rows can agree. We also center the projector test on the row side. No upper schedule, three-body target at 40 sites or asymptotic constant is changed.

## 1. Excluding 17 rows at strength two

Mark a column in a uniform row permutation when all of some symbol class precedes all of another. Two columns cannot be marked together. For separations $A<B$ and $D<E$ in different columns, both $A\cap E$ and $B\cap D$ are nonempty, an ordering contradiction. The [permutation count from #4691](https://github.com/QingyunQian/OpenProblemHunter/tree/be06fe2118bf6380e912aa1fc31eba7e5a1d27fe/problems/PC-090528-ternary-tomography) for sizes $t=(a,b,c)$, $s=a+b+c$, is

$$f(t)=2\sum_{\rm cyc}\left(\binom{a+b}a^{-1}-\binom sa^{-1}\right).$$

Indeed sum all six separation indicators and subtract one for every class wholly first or last against both others. Two separations with no third have one common extreme, and three have two extremes. Thus the costs sum to at most one.

Suppose there are 98 columns on 17 rows. Each class has size at least three. Among sorted triples the cheapest is $(5,6,6)$ of cost $F=1039/102102$. The second costs $7/572$, so at most one column can differ from the cheapest. Keep exactly $h=97$ cheapest columns. Label their small classes 0.

### Agreement budget

Condition the permutation on one or two prescribed initial rows. The conditional mark probabilities multiplied by 90090 are as follows, identifying the two size-six classes up to exchange.

|Prefix of symbols|0|1|00|01 or 10|11|12|
|---|---:|---:|---:|---:|---:|---:|
|Numerator|981|890|2106|606|1420|685|

Here 11 means the same large class and 12 different large classes. These integer entries follow by drawing without replacement until some class runs out while another remains untouched (success), or all classes have appeared (failure). The first event is equivalent to a separation. See the short exact recursion in [audit.py](audit.py).

No row belongs to 42 or more small classes since $42\cdot981+55\cdot890>90090$. For two fixed rows write $a,b$ for the counts of their agreements in small and large classes respectively, and $r_1,r_2$ for their small-class incidences. The two-row budget is

$$685h-79(r_1+r_2)+1579a+735b\le90090.$$

In particular $1579a+735b\le30281$, even allowing 42 incidences per row.

For ordered columns $i,j$, let $T$ be their $3\times3$ intersection table, with column $i$ indexing its rows. Define

$$w_{ij}=\sum_{u,v} c_v\binom{T_{uv}}2,\qquad (c_0,c_1,c_2)=(1579,735,735).$$

Sum over the 40 unordered row pairs agreeing in $i$. The diagonal term is $37840$, hence $\sum_{j\ne i}w_{ij}\le40\cdot30281-37840$.

### The central transposition

Exchange positions 8 and 9, counted from one. Count permutations in units of $7!8!$ corresponding to unordered left and right tails. The total mass is $A=8\cdot9\binom{17}8$.

A mark in $i$ is lost exactly when the exchanged rows $x,y$ are last in class $a$ and first in class $b$ respectively, with the third class $c$ present on both tails. Only the order of these two rows changes. If the third class does not straddle them, another separation survives. Thus the loss mass per column is

$$\sum_{(a,b,c)} t_a t_b\binom{t_c}{8-t_a}=2820,$$

over all six symbol orders. Each loss either reaches an unmarked permutation, whose total available mass is $(1-hF)A$, or switches to another column. Write $g_{ij}$ for the mass switching from $i$ to $j$. Bijectivity and disjointness give

$$\sum_{i\ne j}g_{ij}\ge 2820h-(1-hF)A=1756500/7.$$

Compute the switch mass as follows. For ordered symbols $a,b,c$ of $i$ and $d,e,f$ of $j$, the new separation has $y$ last in $d$ and $x$ first in $e$. Necessarily $T_{ae}=T_{bd}=1$, fixing $x,y$ uniquely. Otherwise a second row of one of these cells would be forced onto both tails. The left tail must contain all remaining rows of $a$ or $d$, and the right tail all remaining rows of $b$ or $e$. These requirements are compatible. Positivity of the other cells ensures both third classes straddle the boundary. Only cell $cf$ is free, so add

$$\binom{T_{cf}}{8-t_a-T_{cd}}$$

with out-of-range values zero. Sum over the 36 choices. The tails are unordered because all their internal orders work.

For every positive integer table with both margins $(5,6,6)$, exhaustive enumeration gives

$$w_{ij}\ge7568+196g_{ij}.$$

There are only 35 tables. The possible $(g,w)$ pairs are
$(0,7568),(3,8303),(5,9038),(6,9038),(6,9882),(10,10617),(15,10508),(18,12087),(30,13557)$.
The agreement budget now gives

$$\sum_{i\ne j}g_{ij}\le h(40\cdot30281-37840-96\cdot7568)/196=10836646/49,$$

strictly below the required mass. This proves the first bound, with smaller arrays excluded by repeating rows.

## 2. Excluding 54 rows at strength three

Conditioning on any one symbol leaves a strength-two array on 98 columns. At 54 rows every marginal must therefore be $(18,18,18)$. For any 18-row slice sum $\nu(t)=\sum_i t_i^2-(\sum_i t_i)^2/3$ over the other 98 columns. With $q=544544/397$, enumeration of triples of sum 18, entries at least three, gives

$$\sum \nu(t)\le q+98\max_t(\nu(t)-q f(t))=1943452/3573.$$

Concatenate all 99 indicator matrices, each right-multiplied by $P=I-J/3$, and let $G$ be their Gram matrix. It has rank at most 54 and trace $99\cdot36$. Thus $\|G\|_F^2/99\ge2376$. But each block row has squared norm at most

$$2\cdot18^2+3\cdot1943452/3573<2376.$$

Indeed the diagonal block is $18P$, and replacing a table $T$ by $PTP$ can only shrink the squared norm of $TP$, which is the sum of the three row costs above. This proves the second bound.

## 3. Excluding 169 rows at strength four

Put $M=169$. Symbol sizes are at least 55 by the previous step, and all pair cells at least 18 by step 1. Sort each margin $t=54\mathbf 1+v$ where $v$ is a positive triple of sum seven. Write $H=I_M-J_M/M$. For the indicator matrices $X_i$ concatenate the blocks $HX_iP$ into $Y$ and set $G=Y^TY$. The orthogonal projector $Q$ onto the row space of $Y$ has trace at most 168.

In block $i$ use the orthogonal contrasts $u=(1,-1,0),(1,1,-2)$. For each let $z$ be its unit normalization supported in that block. Since $Gz$ belongs to the projected space, Cauchy–Schwarz gives

$$z^TQz\ge (z^TGz)^2/\|Gz\|^2.$$

Write $h=u^Tt/M$. The numerator before squaring equals $d=\sum_j t_j(u_j-h)^2/\|u\|^2$. The squared contribution to the denominator from a table $T=X_i^TX_l$ is

$$b(T)=\nu(T^T(u-h\mathbf1))/\|u\|^2.$$

Use $T=\operatorname{diag}(t)$ for the home block. Bound the other 99 terms by the maximum over $T=18J+Z$ with nonnegative integral $Z$, row sums $v$ and all column sums positive. This includes all possible other margins. For each of the four possible $v$, the sum over the two contrasts of

$$\frac{d^2}{b(\operatorname{diag}(t))+99\max b(T)}$$

exceeds $168/100$. These 200 test directions are orthonormal. Summing contradicts the trace bound, completing the proof.

## Independent checks

Run `python3 -I -B verify.py` and `python3 -I -B audit.py` on Python 3.12. The former uses the table formula and centered norms. The latter builds loss events as labeled row sets and intersects them with reversed events, computes prefix probabilities recursively, and distributes seven labeled excess units over cells to evaluate both contrasts in an explicit orthogonal basis. Both implementations passed on two hosts. Exploratory estimates and failed tests in the trace are superseded by these exact checks.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
