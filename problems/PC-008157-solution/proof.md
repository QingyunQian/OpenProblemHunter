# Periodic resets of the full root lose a fixed amount

Use the sign convention $`x=-w_{\rm eff}`$, and write

```math
f_p(x_1,\ldots,x_s)=p\prod_{j=1}^s(1-x_j)^{-1},\qquad p=\lambda.
```

The domain for the **lower bound** is the admissible tree recursion, so every effective message used at a node lies in $`[0,1)`$. The restarted root is the full four-child root. The following two certified inequalities leave a strict gap:

```math
\boxed{\sup_{k\ge1,\,{\rm orders}}\lambda_{\rm restart}(k)
 \ \le\ 115/1000\ <\ 117/1000\ \le\ \lambda_c.}
```

Orders here are all the fixed compass orders and all the relative orders in the question. Neither limit can equal $`\lambda_c`$. In fact the upper bound excludes even a non-attracting admissible fixed point at or above the left threshold.

## 1. Why an obstruction at the bottom can persist

The map is increasing in every input and in $`p`$ until a message reaches one. After that we report failure and never evaluate across a pole. Every output is at least $`p`$. At a fixed point the common leaf value $`x`$ equals the block root, so also $`x\ge p`$. For a true dead end before depth $`k`$ one may use $`p`$ as the lower bound, whether one restarts there or treats it as terminal.

For a finite prefix, replacing its terminal messages by any lower bounds and deleting allowed branches can only decrease its computed values. This follows by induction from the product. Enlarging a history's forbidden set also prunes the ordered subtree. Indeed, on a common path every skipped earlier sibling was either already forbidden or is now added. The larger forbidden set remains larger.

Here is the finite calculation, with exact loop bounds and the independent checker in `check.py`. Directions are east, north, west, south in cyclic order, coded $`0,1,2,3`$. Rotate the whole picture so the first root direction is east. There are six root orders left. For each use either this same compass order throughout, or one of the six permutations of offsets $`0,1,3`$ added modulo four to the incoming direction. Offset two always leads to the forbidden predecessor. This gives 42 cases, with no reflection quotient.

Fix $`p_0=115/1000`$ and let $`D=10^{10}`$. In the following computations integer $`b`$ represents the lower bound $`b/D`$. Begin a vertex with $`a=Dp_0`$. For each available child of value $`b`$ update

```math
a\longleftarrow\left\lfloor\frac{Da}{D-b}\right\rfloor .
```

Report $`D`$ immediately for a failing child or when $`a\ge D`$. At depth zero return the specified integer leaf value. In generating children forbid the current vertex, and after exploring each available neighbor add it to the forbidden set for later siblings. The function `message` implements precisely this recursion. These one-sided conclusions hold for every $`p\ge p_0`$ by monotonicity.

**Prefix.** For $`k\ge9`$ evaluate only nine levels with leaf value $`Dp_0`$. The minimum over the 42 root results is

```math
b_*=3476756033.
```

Thus $`x\ge b_*/D`$ for every proposed fixed point. Any failure in the prefix already precludes it.

**Suffix.** Follow the straight east ray for $`k-7`$ steps. This path is always available. Translate its endpoint to the origin. Its incoming direction is east. In the next seven steps only forbidden sites in the radius-seven lattice ball can matter. Block the eight sites $`(-i,0)`$ for $`1\le i\le8`$. For a relative order also block each $`(-i,\pm1)`$ whose corresponding turn precedes straight. This contains every possible old exclusion relevant to the suffix. The initial root step had east first, and does not require any side exclusions. Including extra blockers only weakens the obstruction. In the compass case east is always first. History prior to this patch cannot contribute any additional relevant exclusions.

Now compute seven levels with this initial forbidden set and leaf value $`b_*`$. For **all 42** choices the recursion reaches $`D`$. These are depth-$`k`$ leaves, whose common restarted message had to be at least $`b_*/D`$. The failure contradicts admissibility. There is no assumption that the upper and lower neighborhoods are disjoint. The first computation bounds the single scalar fixed point and the second uses that bound.

**Small depths.** For $`1\le k\le8`$ start the leaf lower bound at $`Dp_0`$, apply the depth-$`k`$ recursion and feed the result back until failure. By induction every iterate must be a lower bound at a fixed point. The maximum numbers of applications required over the orders, in increasing depth, are

```math
5,\ 3,\ 3,\ 3,\ 3,\ 2,\ 2,\ 2 .
```

This finishes the upper bound. In particular no extrapolation in depth is involved.

## 2. Independent finite-state certificate for the square lattice

The stronger published lower bound in Achlioptas and Zampetakis also suffices. Here is a short separate certificate to avoid any dependence on rounding a published table.

Use the compass order $`0,1,2,3`$. A state is a set of forbidden sites relative to the current vertex, retaining only sites at lattice distance at most two. Start empty. Add the current vertex to the history. For each available direction take a child with the translated history, discarding sites more than two away from the child. Then add the chosen neighbor to the current history before considering the next direction. Breadth-first closure gives 23 states. This tree forgets exclusions, so it contains every true finite induced-subgraph walk tree: on common paths the retained exclusions are a subset of the true ones. An earlier neighbor that does not exist in the finite graph is simply forbidden there from the start.

Put $`P=10^{12}`$, start with the zero vector, and update all states simultaneously using $`p_1=117/1000`$. Start each row with $`a=Pp_1`$, then for each child use **upward** rounding

```math
a\longleftarrow\left\lceil\frac{Pa}{P-b}\right\rceil .
```

The checker performs 400 iterations, checks that all entries are less than $`P`$, and checks equality on one more iteration. The resulting vector, printed in `output.txt`, is therefore a rational supersolution for the unrounded maps. The largest entry is only $`466804502925/P`$.

For completeness, let $`Z_H(z)`$ be the independence polynomial on a finite induced subgraph. For a current vertex $`v`$ write

```math
R_{H,v}=z Z_{H-N[v]}(z)/Z_{H-v}(z).
```

Order its neighbors and delete them in turn from $`H-v`$. The ratio telescopes to $`z\prod_j(1+R_{H_j,v_j})^{-1}`$, where $`H_j`$ excludes $`v`$ and all earlier neighbors. This is exactly the walk recursion above. Induct on graph size. For $`|z|\le p_1`$ its absolute value is bounded by the corresponding supersolution entry, since $`|1+R|\ge1-|R|`$. The decomposition $`Z_H=Z_{H-v}(1+R_{H,v})`$ then gives nonvanishing throughout this disk for all such graphs.

To see the pressure consequence directly, telescope a vertex deletion order and use the analytic logarithms of $`1+R`$. Their magnitudes are uniformly bounded by $`-\log(1-\max x_i)`$ for the supersolution $`x`$. Thus the per-site logarithms on growing boxes form a locally bounded analytic family. Each fixed Taylor coefficient converges: in the multivariate log only monomials with connected support survive, since setting all other variables to zero factors a disconnected induced graph. At fixed order only finitely many shapes contribute up to translation, and the boundary fraction vanishes. Local boundedness and uniqueness of the Taylor limit give analyticity for $`|z|<p_1`$. Hence $`\lambda_c\ge p_1`$.

## 3. Domain and interpretation

The mechanism is a mismatch between the origin of the lattice and a site reached at the end of an already pruned walk. Restoring the full origin message at every boundary site is a stronger alteration than forgetting only distant history.

The interval restriction at **all nodes** is essential to the meaning of a lower bound. Allowing arbitrary rational continuations of the composed map after intermediate denominators change sign can give spurious attractive roots. Already at depth two the formula in positive-message notation is $`p/(1-p/(1-x)^3)^4`$. For large $`p`$ it maps $`[0,1/2]`$ into itself with derivative uniformly $`O(p^{-3})`$, even though every first-layer child is above one. This would give an unbounded “bound” at depth two. Such continuations do not define the effective-weight lower bounds of Example 8.8.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
