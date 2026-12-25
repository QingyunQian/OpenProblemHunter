# Slab twist parity: a counterexample for regions and a proof for boxes

**The two answers differ.** In the formulation of PC-7355, (a) is false. Two tilings of the same contractible 40-cube region have $`z`$-twists differing by one. The selected transformed region is contractible too, with an explicit common completion. Part (b) is true in all three directions. I give a separate proof by commuting signed square operations. Neither argument assumes connectivity by slab moves.

## 1. A relative twist of one

Index cubes by lower corners. In the following descriptions all coordinate ranges include both endpoints. Use the union of

* the cap $`0\le x\le3,\ -2\le y\le-1,\ 0\le z\le2`$, and
* the body $`0\le x,z\le2,\ 0\le y\le1`$ with $`(x,z)=(1,1)`$ omitted.

Every occupied line parallel to $`y`$ is an interval meeting the cap at $`y=-1/2`$ in geometric coordinates, so the region contracts onto a rectangle. A slab is specified by its lowest corner and by the coordinate perpendicular to its large face. Both tilings contain the six normal-$`z`$ slabs starting at $`(i,-2,j)`$ for $`i=0,2`$ and $`j=0,1,2`$. The four remaining slabs are

| normal | $`T_0`$ | $`T_1`$ |
|---|---|---|
| $`z`$ | $`(0,0,0)`$ | $`(1,0,0)`$ |
| $`z`$ | $`(1,0,2)`$ | $`(0,0,2)`$ |
| $`x`$ | $`(2,0,0)`$ | $`(0,0,0)`$ |
| $`x`$ | $`(0,0,1)`$ | $`(2,0,1)`$ |

In the body these just give the two cyclic domino coverings of the eight positions around the missing central position in the $`xz`$ diagram, thickened by two in $`y`$.

![Two covers and their common domino completion](diagram.svg)

Keep $`x+y`$ even. Choose right-handed tilted coordinates

```math
(u,v,z)=((x+y)/2,(y-x)/2,z).
```

The transformed region has floors $`0,1,2`$ with base

```math
\{(0,-2),(1,-2),(-1,-1),(0,-1),(1,-1),(0,0),(1,0)\}
```

and the single cube $`(1,0,1)`$ removed. At every fixed $`v,z`$ the occupied $`u`$ positions are an interval containing 0. Pushing along $`u`$ to the plane through the centers of the $`u=0`$ cubes retracts the region onto a solid rectangular cross-section. In particular there is no topological hole to be filled by a convention for the twist.

### Common exterior

Use the box $`-1\le u\le1,\ -2\le v\le1,\ 0\le z\le3`$ in cube indices. Add four vertical dominoes with lower ends

```math
(-1,-2,0),\quad (-1,-2,2),\quad (-1,0,1),\quad (-1,1,2).
```

Add the following horizontal ones, giving pairs of $`(u,v)`$ columns.

| floor | pairs |
|---|---|
| 0 | $`(-1,0)\to(-1,1)`$ and $`(0,1)\to(1,1)`$ |
| 1 | $`(-1,1)\to(0,1)`$ and $`(1,0)\to(1,1)`$ |
| 2 | $`(0,1)\to(1,1)`$ |
| 3 | $`(-1,-1)\to(-1,0)`$ and $`(0,v)\to(1,v)`$ for each $`v=-2,-1,0,1`$ |

Arrows here only list endpoints. These 14 dominoes cover the complement identically for the two projected tilings. If a larger box is desired, pad by even-width layers with the same exterior on both sides.

### Direct evaluation

Use $`+z`$ for the sweep. Only horizontal dominoes on distinct floors can contribute. Count a pair if the two column sets intersect and use the determinant in the question with upper vector first. Take white at even $`u+v+z`$ (simultaneous reversal is immaterial). Here are the sums **before** division by four:

| lower, upper | 0,1 | 0,2 | 0,3 | 1,2 | 1,3 | 2,3 | sum |
|---|---:|---:|---:|---:|---:|---:|---:|
| $`T_0`$ completed |1|−1|1|−1|−1|1|0|
| $`T_1`$ completed |2|1|1|0|−1|1|4|

One can check the difference with just three horizontal edges. They are $`A:(0,0)\to(1,0)`$, $`B:(1,-1)\to(1,0)`$ and the common $`C:(1,0)\to(1,1)`$ on floor 1. Their white-to-black vectors are respectively $`(1,0),(0,1),(0,1)`$ at the heights used. The order $`A,C,B`$ becomes $`B,C,A`$. The contribution changes from $`-2`$ to $`+2`$. Other horizontal pieces on floors 0 through 2 avoid their changing columns. Floor 3 sees the same two vectors on the same projections below it, just exchanged in height. Thus the completed twists differ by one. The direct calculation needs no Kasteleyn theorem.

This refutes the assertion for general regions **with the common-completion definition in the question**. It uses a noncylinder and does not infer an absolute twist of that noncylinder.

## 2. Box parity via signed matchings

Work in the $`z`$ direction, writing the original box as $`D\times\{0,\ldots,N-1\}`$ in cube indices, and set $`E=\{(x,y)\in D:x+y\text{ even}\}`$. A shift of the bottom height is immaterial. The other directions follow by cyclic permutation. Two side lengths must be even: if any two were odd, their checkerboard classes counted throughout the box would be unequal, whereas each slab has two sites of each class. In particular there is a reference tiling by parallel slabs aligned in the two even directions and repeated in the remaining direction. Its three twists are zero. In any given projection it yields either only vertical dominoes or a single horizontal orientation.

### 2.1. The sign used below

For a domino matching in the tilted cylinder, order all sites first by height and then by any fixed order on $`E`$. List the dominoes in any order, each oriented in its positive axis direction. Multiply the sign of this list of paired endpoints relative to the site order by the product of the edge signs

```math
z:\ 1,\qquad u:\ (-1)^z,\qquad v:\ (-1)^{z+u}.
```

Call the result $`\mathcal S`$. Interchanging two pairs gives no sign. Ratios of these signs are $`(-1)`$ raised to the integer twist difference. Here are details of the reduction, including the balance issue.

1. The undirected edge signs are the lattice Kasteleyn signs in axis order $`(z,u,v)`$. Using black-first pairs gives the determinant matching sign up to a fixed reordering factor. The change to positive-axis pairs is also fixed over all matchings. For lower endpoint with coordinate sum $`s`$ the change is $`(-1)^s`$ with black even. This is the product of the vertex signs $`(-1)^{s(s-1)/2}`$ at the two endpoints, using sums $`s`$ and $`s+1`$. Every site occurs once.
2. Use Klivans and Saldanha, [Lemma 3.6](https://arxiv.org/pdf/2007.08474), for the equality modulo two on cylinders over balanced quadriculated disks, taking ratios to remove labeling conventions. For even $`N`$ one may always enlarge the tilted base to a balanced rectangle, filling the added columns by vertical dominoes. The vertical sweep is unchanged. In comparing matching signs the common added pairs contribute only a fixed factor, by ordering old vertices before new ones.
3. For odd $`N`$ both planar side lengths must be even. The tilted base is balanced, either by existence of a tiling at odd height or by counting parities. It is a disk: each row of fixed $`v`$ is an interval of $`u`$ values cut out by the original bounds on $`u-v`$ and $`u+v`$. Consecutive nonempty rows overlap in at least one column. Indeed the endpoints move by at most one, and a diagonal consisting of a single site can occur only at a corner, with its inward neighbor along the next diagonal in the same column (both dimensions are at least two). Stacking these intervals gives a disk. This justifies the same lemma in the odd case.

It remains to prove that $`\mathcal S`$ is independent of the slab tiling.

### 2.2. A signed transfer through a floor

Keep a bit at **every** position of $`D`$, including the discarded parity. Let $`P_j\subset D`$ be the footprint occupied at floor $`j`$ by slabs coming up from below, with $`P_0=P_N=\varnothing`$. Let $`F_j`$ be the collection of $`2\times2`$ footprints of horizontal slabs at that floor. The disjoint decomposition is

```math
D=P_j\ \sqcup\ \bigsqcup_{a\in F_j}a\ \sqcup\ P_{j+1}.
```

Write $`p_j=P_j\cap E`$. Introduce generators $`e_i`$ for $`i\in E`$ with $`e_i^2=1`$ and $`e_i e_h=-e_h e_i`$ for $`i\ne h`$. Write $`e_A`$ for an ordered word on a subset and $`G=e_E`$. For each square $`a`$, its two retained sites are the lower and upper ends $`i,h`$ of a horizontal edge in positive-axis orientation. Put $`H_a=k_a e_i e_h`$, where $`k_a`$ is the sign of this edge at height zero. Its actual sign on floor $`j`$ has the extra factor $`(-1)^j`$. The $`H_a`$ on a given floor commute since they are disjoint. Define $`\mu_j=\pm1`$ by

```math
e_{p_j}\Big(\prod_{a\in F_j}H_a\Big)e_{p_{j+1}}=\mu_j G .
```

Counting inversions gives

```math
\mathcal S=(-1)^{\sum_j j|F_j|}\prod_j\mu_j
 \prod_{j=1}^{N-1}(-1)^{\binom{|p_j|}{2}}.
```

Indeed list horizontal pairs at each floor followed by the outgoing vertical pairs in their planar order. Separating the lower and upper ends of those vertical pairs costs exactly the binomial exponent. The resulting floor order is incoming, horizontal, outgoing, exactly the word defining $`\mu_j`$.

On a state indexed by $`P\subset D`$, store the word $`e_{P\cap E}`$ with a scalar coefficient. A square operation toggles its four bits by symmetric difference and multiplies the word on the right by $`H_a`$. A floor operation toggles all bits and multiplies on the left by $`G`$. In both cases the resulting word is a signed multiple of the correct new ordered word. Starting empty, apply the squares in $`F_j`$ and then the floor operation. The displayed word identity shows that the resulting multiplier at this step is

```math
G^2\mu_j\,(-1)^{\binom{|p_{j+1}|}{2}},
```

since $`e_A^{-1}=(-1)^{\binom{|A|}{2}}e_A`$. Here $`G^2`$ is a fixed sign. Thus the final coefficient starting from 1 equals $`\mathcal S`$ up to $`(G^2)^N`$ and the extra sign $`(-1)^{\sum_j j|F_j|}`$.

### 2.3. Making the operations commute

Modify the square operation for $`a`$ of lowest position $`(i,j)`$ by the scalar sign

```math
(-1)^{\sum_{p\in P\cap a} m_a(p)},\qquad
 m_a(x,y)=(x-i)y+(y-j)(x+1)\pmod2 .
```

The $`j`$ in this formula is a planar coordinate. In the actual sweep each square is disjoint from the bits currently set, so this modification never changes the computed coefficient. Denote the modified operation by $`U_a`$.

The sum of $`m_a`$ over its four positions is even. Consequently $`U_a`$ commutes with the floor operation (left and right multiplications commute), and $`U_a^2=-1`$ since $`H_a^2=-1`$. Two distinct square operations commute precisely when the following exponent vanishes:

```math
\sum_{p\in a\cap b}\left({\bf1}_{p\in E}+m_a(p)+m_b(p)\right)\pmod2.
```

The first term counts common generators when exchanging the two length-two words, and the others count the changed input bits of the scalar signs. For a single common corner the sum of masks is $`y+x+1={\bf1}_{p\in E}`$ modulo two. For a shared vertical edge the mask difference is $`y`$ at its two sites, and for a shared horizontal edge it is $`x+1`$. In each case their sum is odd and the edge contains exactly one retained site. Disjoint squares commute as well.

### 2.4. Counting the remaining signs

Let $`n_a^+,n_a^-`$ count occurrences of footprint $`a`$ on even and odd levels. The integers $`n_a^+-n_a^-`$ are independent of the tiling. At each planar position the signed sum of horizontal coverings is fixed, since all vertical slabs occupy consecutive heights. Equivalently,

```math
\sum_a (n_a^+-n_a^-){\bf1}_a
 =\left(\sum_{j=0}^{N-1}(-1)^j\right){\bf1}_D .
```

Finite translates of a $`2\times2`$ indicator are linearly independent: in Laurent polynomials this is multiplication by $`(1+X)(1+Y)`$, which has zero kernel.

Now bring all floor operations together and all square operations into a fixed order. For two tilings the variations $`\delta n_a^+=\delta n_a^-`$ are equal, so $`U_a^2=-1`$ makes the ratio of final coefficients $`(-1)^{\sum_a\delta n_a^-}`$. The remaining height sign in $`\mathcal S`$ has **the very same ratio**, because $`\sum_j j|F_j|\equiv\sum_a n_a^-\pmod2`$. The signs cancel. Hence $`\mathcal S`$ is constant. Comparing with the parallel reference proves that every box twist in every direction is even.

The argument uses the same full floor operation at each height. A nonconstant cross-section need not commute with the modified square operations, in accord with Section 1.

## 3. Reproduction

[check.py](check.py) uses only integer arithmetic in the twist sums. It verifies disjoint coverage, the common exterior, all three sweeps of both completions, and the local sign identities. It also enumerates every slab tiling in five small boxes, including 561,689 tilings of the $`4\times4\times5`$ box. The finite checks are independent of the all-size proof. [diagram.py](diagram.py) draws the diagram from the same coordinates.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
