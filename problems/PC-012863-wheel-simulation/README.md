# PC-12863 · Adaptive quantum computation excluding the five-wheel

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12863) · Partial solution for a non-circle forbidden graph.

**Result.** Geelen's simulation conjecture holds for $`H=W_5`$, the wheel with a **five-vertex rim and one hub**. The input is the graph itself. No auxiliary decomposition or access to marginal probabilities is required. We give a uniform randomized polynomial-time simulation to inverse-polynomial total variation error. This implies BPP for bounded-error decision. We also give a sufficient condition on split components allowing unboundedly many non-circle components, even with a logarithmic budget of specified subset complementations **per component**.

The result uses three previous theorems. Geelen classified the $`W_5`$-vertex-minor-free graphs. Harrison, Iyer, Parekh, Thompson and Zhao computed product probabilities for circle graph states. Bravyi, Gosset and Liu gave the gate-by-gate simulation principle. Our step is closure of the requisite evaluation problem under arbitrary split trees, with phase recovery, precision accounting and local perturbations. No general vertex-minor structure conjecture is assumed.

## 1. A polynomial with a one-bit interface

For a graph $G$ and arbitrary complex rows $`w_i=(w_i(0),w_i(1))`$, write

$$
Z_G(w)=\sum_{x\in\{0,1\}^{V(G)}}(-1)^{\sum_{ij\in E(G)}x_ix_j}\prod_i w_i(x_i).
$$

Edges are counted once. This is $`2^{|V|/2}`$ times the product-bra amplitude on the graph state, with the entries already in bra convention. It multiplies on disjoint unions.

A split has sides $X,Y$ of size at least two, with crossing edges exactly $A\times B$, $A\subset X$, $B\subset Y$ (inclusions here allow equality). In a connected graph both sets are nonempty. Its two factors are the induced sides with a marker appended adjacent to $A$ or $B$, respectively. Each factor occurs as an induced subgraph by using one vertex of the opposite active set as the marker.

Let $`P_s`$ be the value on the first factor with marker row $`(1,(-1)^s)`$, for $s=0,1$. The marker performs the sum $`1+(-1)^{s+\sum_A x_i}`$. Thus $`P_s/2`$ is the restricted sum at parity $s$. The value on the joined graph is exactly the value on the second factor with marker row

$$
(P_0/2,P_1/2).
$$

Indeed at parity $t$ on the second side this row contributes $`(P_0+(-1)^t P_1)/2`$, giving precisely the sign $`(-1)^{st}`$ on the first-side sector $s$. Equivalently, if $`C_0,C_1`$ are **fixed-marker** contractions at rows $`(1,0),(0,1)`$ of the first factor, then $`P_s=C_0+(-1)^s C_1`$.

Root the factor tree. Compute a child message once and substitute its row on the matched parent marker. Equivalently the two matching marker bits have edge tensor $`\frac12\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)`$ by the formula. Expanding a node by another split leaves its old marker legs in place, so induction works with any number of incident edges. After substitution there are two oracle calls at each nonroot and one at the root, irrespective of depth and degree. Splitting preserves the sum of factor sizes minus two per factor, with each resulting size at least three. Thus all nontrivial components use linearly many bags and total vertices, counted with multiplicity.

## 2. Recovering amplitudes from the circle-graph probability algorithm

[Harrison et al., Theorem 7.2](https://arxiv.org/pdf/2510.05557v2) give a polynomial-time Pfaffian for the squared modulus on normalized product states. For arbitrary Gaussian rational rows we multiply by their squared norms and by $2^b$ on a bag of order $b$. A zero row returns zero. This is exact rational arithmetic. The input to the local covariance blocks in their Section 6 consists of normalized one-site expectations, obtainable by dividing quadratic forms by the squared norms. The matching data have signed entries. Rational Pfaffians of polynomial dimension and input bit length can be computed in polynomial bit complexity by elimination, with intermediate ratios bounded by sub-Pfaffians. Circle recognition and finding a chord model are polynomial-time classical algorithms.

Here is a black-box alternative to tracking fermionic phases. Interpolate all rows at once from $`(1,0)`$ to their specified values with the same complex parameter $z$. The resulting polynomial $`q(z)`$ has degree at most $b$, $`q(0)=1`$, and $`q(1)=Z_G(w)`$. From the probability oracle at $z=x+iy$ on the integer grid $0\le x,y\le2b$ interpolate

$$
R(x,y)=q(x+iy)\bar q(x-iy),
$$

where the bar conjugates coefficients. Its degree in each variable is at most $2b$. Substitution of **formal complex arguments** gives $`R(1/2,-i/2)=q(1)\bar q(0)=Z_G(w)`$. Zero values on the grid cause no divisions. Ordinary Lagrange weights here have polynomial bit length.

## 3. Applying the structural theorem

Use a polynomial-time split decomposition, continuing through cliques and stars if desired. One can choose any nontrivial splits, since the induced-factor observation preserves the exclusion. For references see [Kim and Oum, Section 6 and Theorem 8.2](https://dimag.ibs.re.kr/home/donggyu/wp-content/uploads/sites/16/2023/04/2023-survey-Vertex-minors-of-graphs.pdf), quoting J. Geelen, *Matchings, matroids and unimodular matrices*, Waterloo doctoral thesis (1996), Theorem 5.14. Every prime piece of a connected graph excluding $`W_5`$ as a vertex-minor is a circle graph or locally equivalent to $`W_7,F_7`$ or the cube $`Q_3`$. All exceptions have order at most eight. Small pieces are evaluated by direct summation and larger ones by Section 2. The simulator need not decide the exclusion promise.

This case reaches beyond both circle graphs and bounded rank-width. Join $`W_7`$ by a single bridge to a connected circle graph of arbitrarily large rank-width. A bridge is realized by appending pendant markers at its endpoints and joining on them. A pendant extension itself is a 1-join with a three-vertex path (replace the chosen vertex by the middle and a leaf, using the other leaf as marker). Thus the classification preserves exclusion. The wheel remains induced, so Bouchet's obstruction theorem (Theorem 8.1 of the survey) excludes circle membership. The circle side remains induced and gives the rank-width lower bound. For unbounded width of circle graphs see [Hahn et al.](https://arxiv.org/abs/2603.08847).

## 4. Further sufficient conditions

Each bag can independently have $`O(\log n)`$ specified subset complementations separating it from a circle graph. On the bits of a toggled set of weight $j$, the extra factor is

$$
(-1)^{\binom j2}=\tfrac{1-i}{2}i^j+\tfrac{1+i}{2}(-i)^j.
$$

Expand these choices inside **one bag evaluation**. They only multiply the one-entries of its rows, including marker rows. Even overlapping subsets work. The polynomial expansion cost per bag adds over the tree. This covers supplied binary symmetric rank-$`p`$ perturbations for $`p=O(\log n)`$ by [Davies and Jena, Lemma 4.1](https://arxiv.org/pdf/2504.00291v2) using at most $p+1$ toggles. Alternatively binary symmetric elimination splits off rank-one forms and alternating two-dimensional blocks, and $`uv^T+vu^T=(u+v)(u+v)^T+uu^T+vv^T`$ needs only three toggles after ignoring the diagonal.

One can also delete a fixed number of vertices per bag to obtain a circle graph, finding them by enumeration. Sum over assignments on these vertices and incorporate their incident phases into the other rows. These extensions do not require a global bound on how many exceptional vertices occur.

## 5. From amplitudes to uniform BPP simulation

For rational inputs, tree evaluation has polynomial bit length. Expand an intermediate message over the subtree's marker bits and physical bits. There are only exponentially many terms in the total bag size, with one input entry per physical vertex, signs and one factor $1/2$ per internal tree edge. All denominators divide a product of the original row denominators times a power of two of linear exponent. Reduced message sizes are therefore polynomial, even on a path. Store reduced fractions between calls. Section 2 and any local expansions use only polynomial extra bits on those inputs.

In the projective case start with a uniform computational string. Maintain a sample from the full joint distribution of outcomes so far and virtual computational outcomes on the remaining sites. The controller chooses a site and basis from the actual history. Keep all other bits and resample that site's outcome with weights the two squared full amplitudes in the new basis. Their sum equals the old two-weight sum by unitarity. This proves the invariant, including adaptive choice of site. It is the [Bravyi–Gosset–Liu method](https://doi.org/10.1103/PhysRevLett.128.220503). For an explicit local instrument keep a virtual computational bit also on the output site. Apply the same update to pairs consisting of a Kraus label and a new virtual bit. Sum preservation follows by completeness. A hidden Kraus label can be sampled and kept internal. The bra rows are the final virtual bras multiplied by the local branch operators in time order. This version assumes polynomially many explicit local outcomes per step.

For clarity about precision, round the entries of each chosen local isometry (stack its Kraus matrices) to dyadic rationals with operator norm error at most $\epsilon$. At a fixed history and other virtual bits, let $v$ be the two-entry vector before that update. Use the exact rounded rows and normalize the resulting weights within this fiber. The new squared mass before normalization differs from $`\|v\|^2`$ by at most $`(2\epsilon+\epsilon^2)\|v\|^2`$. This comparison does not divide the error by a rare-event probability. More explicitly, let $`M_j`$ be the unnormalized joint masses from the rounded branch products after $j$ steps. Their total is at most $`(1+\epsilon)^{2j}`$. Applying the normalized resampling kernel to $`M_j`$ differs from $`M_{j+1}`$ in total $`\ell_1`$ by at most $`(2\epsilon+\epsilon^2)(1+\epsilon)^{2j}`$. Zero-mass fibers can use any rule. Kernels contract $`\ell_1`$, so these errors add. The global history-recording isometry products themselves differ in norm by at most $`(1+\epsilon)^L-1`$ after $L$ operations by telescoping, bounding the additional squared-mass error by $`(1+\epsilon)^{2L}-1`$. Thus choosing $\epsilon$ sufficiently small of order desired error divided by $L$ works. Sampling rational probabilities to comparable additive total variation per step uses polynomially many fair bits. The usual efficient classical specifications allow this precision, and a fixed bounded-error decision gap survives by amplification.

No argument here reduces arbitrary larger forbidden graphs to these bags. In particular bounded-rank cuts of rank two or more can expose multiple correlated marker bits per neighbor. A product-row oracle alone need not absorb unboundedly many such messages.

## Reproduction

Run **python3 check.py** using standard Python with assertions enabled. It tests finite instances of the interface, phase interpolation and clique expansions by exact direct sums. It is a verification of the new reductions, not an implementation of the cited circle-graph simulator.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
