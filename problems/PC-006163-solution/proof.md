# Sufficiency of both five-variable inequality families by explicit n-copy ranks

## Theorem and notation

For every positive integer $`n`$, the answer to PC-6163 is **yes**. The two families, including the indicated substitutions and symmetries, suffice. We prove sufficiency constructively. Necessity was proved by [Csirmaz and Csirmaz, Theorems 11 and 16 and the previous-generation substitutions](https://arxiv.org/pdf/2512.23316).

Use conditional-rank notation $`H(a|b)=f(ab)-f(b)`$ and $`I(a;b|c)`$ for the submodularity expression in the question. In particular, let

```math
 A=H(a|b),\quad B=H(b|a),\quad P=I(a;b),\quad
 x_e=I(a;e|b),\quad y_e=I(b;e|a),\quad P_e=I(a;b|e).
```

Then $`Q_e=x_e+y_e`$. For $`z`$ abbreviate $`u=x_z,\ v=y_z,\ Z=u+v`$. Only the restrictions to $`abcd`$ and $`abz`$ must be preserved. All constructions below concern those two restrictions.

## Reductions

1. Remove $`H(z|ab)`$ as a modular summand supported on $`z`$, restoring it at the end. It cancels in all given inequalities. The remaining triple is a polymatroid: the smallest marginal of $`z`$ is precisely the amount removed. Its data in addition to $`A,B,P`$ are $`u,v,P_z`$, and
```math
 H(z)=u+v+P-P_z,\qquad H(z|a)=v,\qquad H(z|b)=u .
 \tag{1}
```
2. It suffices for now to handle $`0\le P_z\le P`$. Indeed, if $`P_z>P`$, first construct the required copy **without** $`z`$. All the hypotheses involving only $`c,d`$ remain available. The proof below explicitly constructs this rank, say $`g_0`$. Extend it by
```math
 g(Rz)=\min_{D\subseteq ab}\{g_0(R\cup D)+H(z|D)\},
 \qquad g(R)=g_0(R).
 \tag{2}
```
Here $`D\mapsto H(z|D)`$ is submodular since its only two-point test is $`P_z-P\ge0`$, by (1). Thus the joint expression in $`R,D`$ is submodular, and taking the minimum preserves submodularity by using the union and intersection of two minimizers. For a mixed comparison with $`g_0(S)`$, apply submodularity of $`g_0`$ to $`R\cup D,S`$ and use $`D`$ for the union term, with monotonicity for the intersection. Monotonicity of (2) is immediate. On subsets $`R\subseteq ab`$ equality is attained at $`D=R`$, with no smaller value possible by the triple's submodularity and monotonicity. Above $`ab`$ the extension adds zero. So (2) preserves the entire specification.
3. For $`P_z\le P`$, the triple data form the box
```math
 0\le u\le A,\qquad 0\le v\le B,\qquad 0\le P_z\le P .
 \tag{3}
```
These ranges are necessary by Shannon inequalities and suffice by taking a common part of size $`P`$ and two private parts of sizes $`A,B`$, with $`z`$ selecting sizes $`P-P_z,u,v`$ respectively. In particular the three coordinates can be split independently between conic summands of the four-element rank within their respective capacities.

If the four-element rank has all six Ingleton quantities nonnegative, it lies in the closed linear rank cone on four elements ([Claim 21](https://arxiv.org/pdf/2509.12439)). Use [Lemma 9](https://arxiv.org/pdf/2512.23316) or glue subspace representations of the blocks over the common span of $`a,b`$, with complementary directions independent across blocks. A triple from (3) can be placed inside that span by choosing subspaces of the three parts above. Scaling, adding ranks and taking limits allow real values. To justify limits, split the three coordinates proportionally or truncate to the approximating capacities, and note every enlarged subset rank is bounded by the sum of its prescribed singleton ranks. Thus a subsequential limit exists for each fixed $`n`$.

### Negative Ingleton coordinates

Use an ordered relabeling $`(p,q,r,s)`$ of $`(a,b,c,d)`$ with $`[pqrs]<0`$, and scale to $`[pqrs]=-1`$. By the allowed swaps, the three orders to consider are $`abcd,acbd,cdab`$. In these coordinates the rank on four elements is the sum of the following functions:

* $`V`$, with singletons 2, pairs 3 except $`rs`$ of rank 4, and triples and the full set of rank 4.
* Nonnegative multiples of the uniform ranks $`U_{m,L}(R)=\min(m,|R\cap L|)`$ in the table.
* The four modular singleton contributions $`H(i|\{p,q,r,s\}\setminus i)`$.

| Coefficient | Uniform rank |
|---|---|
| $`I(p;q|r)`$ | $`U_{1,pqs}`$ |
| $`I(p;r|q)`$ | $`U_{1,pr}`$ |
| $`I(q;r|p)`$ | $`U_{1,qr}`$ |
| $`I(p;q|s)`$ | $`U_{1,pqr}`$ |
| $`I(p;s|q)`$ | $`U_{1,ps}`$ |
| $`I(q;s|p)`$ | $`U_{1,qs}`$ |
| $`I(r;s|p)`$ | $`U_{2,prs}`$ |
| $`I(r;s|q)`$ | $`U_{2,qrs}`$ |
| $`I(r;s)`$ | $`U_{1,pqrs}`$ |
| $`I(p;q|rs)`$ | $`U_{3,pqrs}`$ |

This is a change of coordinates on the 15-dimensional space of normalized functions. Direct substitution in the ten displayed coordinates, four modular coordinates and Ingleton coordinate gives the identity matrix with the $`V`$ diagonal changed to $`-1`$. This also gives an elementary verification of the decomposition. The table uses the coordinate order of Section 5 of the source. All summands other than $`V`$ are linear.

For order $`cdab`$, $`V`$ has $`I(a;b)=0`$. It can therefore be glued over the modular base $`ab`$ with any compatible triple and any number of copies by Lemma 7 of the source. Indeed the gluing rank on outside sets $`R_i`$ and base subset $`J`$ minimizes
$`f(D)+\sum_i [f_i(R_iD)-f(D)]`$ over $`J\subseteq D\subseteq ab`$. Modularity makes the objective jointly submodular, and above the whole base the sum gives independence. Split the triple by (3) and use linearity for the other summands. This finishes that order.

For each of the two remaining orders we specify a **part** of the four-element rank containing $`V`$ and certain amounts from the table. All unused amounts are linear. We use a subscript $`*`$ to denote the chosen part when needed. Assign it
```math
 u_*=\min(u,A_*),\quad v_*=\min(v,B_*),\quad
 (P_z)_*=\min(P_z,P_*) .
 \tag{4}
```
The remainder fits (3). In both constructions $`A_*,B_*\ge1`$, so truncating $`u,v`$ cannot affect any expression $`(1-Z-t)_+`$ for $`t\ge0`$, where $`r_+=\max(r,0)`$. The $`z`$ inequalities below give a lower limit for $`(P_z)_*`$ no larger than $`P_*`$. It suffices to attain that lower limit: the upper endpoint $`P_*`$ follows from (2) with the same $`u_*,v_*`$ and equality $`P_z=P_*`$, and intermediate values follow by convex combination. When no $`z`$ is needed just omit it. From now on letters for rank parameters in a construction denote those of the chosen part, dropping stars.

## How to verify the enlarged rank

An outside set $`R`$ consists of singletons from the $`n`$ pairs and possibly $`z`$. A block is occupied if either or both of its letters are selected. Let $`o`$ count occupied blocks and $`e=1_{z\in R}`$. Both constructions specify
```math
 h_R=A+B+P+o,\qquad
 A_R,\ B_R,\ P_R,\qquad S_R=A_R+B_R+P_R .
```
Define all ranks by
```math
 g(abR)=h_R,\qquad g(aR)=h_R-B_R,\qquad
 g(bR)=h_R-A_R,\qquad g(R)=h_R-S_R .
 \tag{5}
```
The chosen parts have $`H(c|ab)=H(d|ab)=H(cd|ab)=1`$. Thus the first formula imposes exactly the conditional independence required.

Here is the full checklist. All three residuals $`A_R,B_R,P_R`$ are nonnegative and $`A_R,B_R,A_R+P_R,B_R+P_R`$ must be nonincreasing under inclusion. These ensure the tests involving a base letter, since $`P_R=I_g(a;b|R)`$. For two outside letters $`i,j`$ absent from $`R`$, and $`T=A,B,S`$, require
```math
 \Delta_i T(R)=T_R-T_{Ri},\qquad
 \Delta_i T(R)-\Delta_i T(Rj)\ge -1_{\{i,j\}\text{ one pair}} .
 \tag{6}
```
Indeed the outside two-letter test on $`h_R`$ equals one for partners and zero otherwise, giving (6) after subtracting the relevant residual. Monotonicity for outside letters follows from the nonnegative increments above $`ab`$ and submodularity. These are all elemental tests. We also check normalization and the prescribed restrictions.

## Order $`abcd`$

Write $`x=x_c,\ y=y_c,\ r=x_d,\ s=y_d`$, $`C=x+y,\ D=r+s`$. Retain all four coefficients in the table. Define
```math
 F_m(t)=\sum_{i+j<m}\binom{i+j}{i}(1-t-iC-jD)_+,\qquad F_0=0 .
 \tag{7}
```
The first family gives precisely
$`P_c\ge F_{n-1}(C),\ P_d\ge F_{n-1}(D),\ P_z\ge F_n(Z)`$
on the original normalized rank. Indeed to maximize the required lower bound one takes all positive terms, a downset. Retain just the displayed lower bounds as the two coefficients $`I(a;b|c),I(a;b|d)`$ in the table, with all further coefficients zero. The selected rank has
```math
 A=1+x+r,\quad B=1+y+s,\quad
 P=1+F_{n-1}(C)+F_{n-1}(D)=F_n(0)
```
by the recursion
```math
 F_m(t)=(1-t)_++F_{m-1}(t+C)+F_{m-1}(t+D) \quad(m\ge1).
 \tag{8}
```
It follows by Pascal's rule. In particular (4) permits $`P_z=F_n(Z)`$ as the lower endpoint.

If any pair is complete in $`R`$, put $`A_R=B_R=P_R=0`$. Otherwise let $`k,l`$ count the single $`c,d`$ entries respectively, and set
```math
 U=kx+lr+eu,\quad W=ky+ls+ev,\qquad
 A_R=(A-U)_+,\quad B_R=(B-W)_+,\quad
 P_R=F_{n-k-l}(U+W).
 \tag{9}
```
At the empty set these equal $`A,B,P`$, normalizing (5). At $`c`$ they are $`A-x,B-y,F_{n-1}(C)`$, and similarly at $`d`$. At $`cd`$ they vanish. These values and $`h_R`$ are exactly the selected rank by substitution in the table. At $`z`$ formula (9) has the assigned triple data by (1).

All residuals are nonincreasing. Across different blocks, each has decreasing drops as in (6). For the positive parts this follows by convexity. For (7), a drop from adding $`c`$ or $`d`$ has two contributions, the summands lost at the last level and the positive-part differences for the retained summands. Equivalently use (8): the drop from adding $`c`$ is $`(1-t)_++F_{m-1}(t+D)`$, decreasing when $`t`$ increases or $`m`$ falls. The same holds for $`d`$. The drop from adding $`z`$ is a sum of positive-part differences with argument increment $`Z`$, again decreasing. Completing a pair simply drops each residual to zero, so comparison with another block still works.

For the within-pair test only a context with no previous complete pair matters. For a nonnegative $`t`$ and $`x,r\ge0`$,
```math
 (1+x+r-t)_+-(1+r-t)_+-(1+x-t)_+
 \ \ge -(1-t)_+ .
```
This is the mixed difference of a convex function. Thus the left side of (6) for $`A`$ is at least $`-(1-U)_+`$ and for $`B`$ at least $`-(1-W)_+`$. The contribution of $`P`$ is exactly $`(1-U-W)_+`$ by (8). Their sum is at least $`-1`$ because
$`(1-U)_++(1-W)_+-(1-U-W)_+\le1`$.
This proves (6).

## Order $`acbd`$

Use $`x=x_c,\ y=y_c,\ C=x+y`$ again. In the relabeled table keep $`x,y`$ in full and keep just the following amount of $`I(a;b|c)`$:
```math
 p_1(0),\qquad
 p_j(t)=\sum_{i=j}^{n-1}(1-iC-t)_+,\qquad 0\le j\le n .
 \tag{10}
```
Put all other coefficients besides $`V`$ equal to zero. The second family guarantees the required $`P_c\ge p_1(0)`$ and $`P_z\ge p_0(Z)`$ before splitting: maximize the sums over prefix lengths, allowing zero. In the selected part
```math
 A=1+x,\qquad B=1+y,\qquad P=p_0(0)=1+p_1(0) .
```
We construct the lower endpoint $`P_z=p_0(Z)`$.

Let $`k`$ be the number of isolated $`c`$ entries, $`d^+`$ indicate that **any** $`d`$ is present and $`m^+`$ that some pair is complete. Use
```math
 A_R=(1-d^+)(1+x-kx-eu)_+,\quad
 B_R=(1-m^+)(1+y-ky-ev)_+,\quad
 P_R=p_{o-d^+}(eZ).
 \tag{11}
```
The subtraction in the index is once for the entire set. In particular at $`c,d,cd`$ the residual triples are respectively
```math
 (1,1,P-1),\qquad (0,B,P),\qquad (0,0,P).
```
Together with the empty and $`z`$ values these reproduce the relabeled table and (1). Notice that $`P_R`$ can **increase** when a first $`d`$ completes an occupied block. This is why simply using a nonincreasing residual for $`P_R`$ in both orders would be inadequate.

We check (5)–(6) in detail. Across distinct blocks $`A_R`$ and $`B_R`$ decrease with decreasing drops. Each is a truncated affine function until it is set to zero by the first $`d`$ or the first completed pair, respectively. Before that event the effect of the added letter on the affine cost is fixed by its own block. Setting the residual to zero gives a drop equal to its current value, which only decreases as other blocks grow. For partners in an empty block the $`A`$ test has nonnegative left side and the $`B`$ test has left side at least $`-1`$, since after adding a fresh $`c`$ one has $`B_{Rc}\le1`$ and after adding both it is zero.

The possible rise of $`P_R`$ occurs when $`R`$ has $`k\ge1`$ isolated $`c`$'s, no $`d`$, and one adds the partner of one of them. Write
```math
 X=(k-1)x+eu,\qquad Y=(k-1)y+ev .
```
The rise is $`(1-X-Y)_+`$, at most each of $`A_R=(1-X)_+`$ and $`B_R=(1-Y)_+`$. Both vanish after the step. This proves the required monotonicities of the sums with $`P`$.

**Two different blocks for $`S`$.** If some $`d`$ is already present, the index $`o-1`$ increases by one for a fresh block and stays constant for a completion. The drops of $`p_j(t)`$ on advancing the index are $`(1-jC-t)_+`$. These decrease with $`j,t`$, and the drop on adding $`z`$ decreases with $`j`$ as well. The same argument works with index $`o`$ when there is no $`d`$ and neither new letter is a $`d`$.

Now let no $`d`$ be present and compare the drop from adding $`d_i`$ before and after one other addition in a different block, including the possible $`z`$.

* If block $`i`$ is empty, the initial drop of $`S`$ is $`A_R`$. It only decreases if the other letter is a $`c`$ or $`z`$. If the other letter is a $`d`$, the new drop is $`(1-jC-eZ)_+`$ with $`j=k`$ for another fresh block or $`j=k-1`$ for a completion. Either is at most $`(1+x-kx-eu)_+=A_R`$.
* If block $`i`$ contains $`c_i`$, the initial drop is
```math
 (1-X)_++(1-Y)_+-(1-X-Y)_+ .
```
This is nonincreasing separately in $`X,Y\ge0`$, treating the other letter $`c`$ or $`z`$. If the other letter is a $`d`$, then completing block $`i`$ has no further effect on the index or on $`A`$, so the new drop is at most $`B_R=(1-Y)_+`$, which is bounded by the initial drop.

**Partners for $`S`$.** Write $`j=o-d^+`$ in the original context $`R`$ missing both partners. If a $`d`$ is already present, adding either partner or both raises the index once. Adding one to the left side of (6) gives
```math
 1-B_{Rc}+p_j(eZ)-p_{j+1}(eZ)\ge0 .
```
If no $`d`$ was present, the index rises only for the lone new $`c`$. The corresponding expression is
```math
 1+A_R-A_{Rc}-B_{Rc}+p_j(eZ)-p_{j+1}(eZ)\ge0 .
```
Both use $`B_{Rc}\le1`$. This completes the last check.

## Conclusion and verification

All remaining linear summands can be added back, (2) or convex interpolation supplies the requested $`z`$ when necessary, and rescaling restores the original normalization. No rank on a mixed original set such as $`cdz`$ needed to be prescribed under Definition 2.

The [verifier](check.py) first tests every entry of the 15-coordinate change of basis. It then checks the two rank formulas on integer parameters, directly on every subset for $`n=1,2,3,4`$ and by all occupancy types for $`n=12,27`$. In the latter tests it iterates over both fresh letters, both ways to complete a singleton, the addition of $`z`$ and the separate within-pair test. The proof for all $`n`$ does not interpolate from these tests.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
