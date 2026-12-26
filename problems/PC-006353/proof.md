# Complete monomial lists for three Hermitian AME constructions

[Machine-readable representatives and orders](trace/check.txt) · [exhaustive program](verify.py)

**Result.** Over 25 there are exactly two classes, so the known class and its conjugate exhaust the unrestricted length-twelve question. Over 121 and 169 there are exactly three and one hundred classes, respectively, in the requested group-circulant family. Equivalence and automorphisms throughout allow arbitrary permutations of **all** columns.

|field size|number of classes|projective order|unitary monomial order|full monomial order|
|---:|---:|---:|---:|---:|
|25|2|18|108|432|
|121|2|18|216|2160|
|121|1|36|432|4320|
|169|92|9|126|1512|
|169|7|18|252|3024|
|169|1|36|504|6048|

Each `rep` line lists $q$, class index, intermediate hits, orders and the right block of $[I|A]$ after the vertical bar. For 25 read six rows. For 121 and 169 read one kernel in order $x+3y$, $0\le x,y<3$, and set $A_{ij}=a(j-i)$ using componentwise subtraction. Encode $a+bu$ as $a+qb$, with $u^2=2$ in all three fields. No field automorphisms are quotiented out.

[Bevins and Bidav](https://arxiv.org/abs/2608.05781) established existence. [The Ideosphere enumeration](https://ideosphere.ai/papers/ame-mds) distinguishes two length-twelve orbits and gives order 108 in the norm-preserving convention. Here is a completeness argument independent of their particular representatives.

## 1. Exhausting length twelve

Every seven-subset supports a unique projective minimum word. Indeed vanishing on its five-point complement imposes five independent conditions and no further zero is possible. Among all these words choose one with lexicographically least sorted list of the seven entry norms, minimizing also over scalar multiples. Its norms sum to zero. The routine `patterns` lists all nondecreasing seven-tuples in $\{1,2,3,4\}$ with zero sum modulo five and minimal under common scaling. Permute the support first. Independent unit-norm scalings realize the fixed norm roots $x_j$ for this word. Write $w_j=N(x_j)$.

Projection on the other five positions is surjective. Take five rows projecting to separate axes. Their support coordinates are $x_j r_j$. Adding the first word and rescaling each row sets $r_0=0,r_1=1$. Equal ratios at two sites would allow a word supported on at most six positions, so all seven entries are distinct. Put $R_0=\mathbf1$. Given $h$ rows on this support, the next row satisfies
$$
 \sum_{j=0}^6 w_j\overline{R_{ij}}r_j=0,\quad 0\le i<h.
$$
The columns $2,\ldots,h+1$ form an invertible minor. A dependence of the rows there would yield a word zero on these $h$ positions and the $6-h$ unused axes, impossible. Accordingly `grow` solves for these variables and tries every assignment of the remaining $5-h$ free entries compatible with distinctness. The extra axis has norm $-\sum w_j N(r_j)\ne0$. Choose one fixed root there since phase is immaterial.

The additional reductions are necessary or orbit preserving.

* For the first new row, permute tied weights and renormalize the first two entries to 0,1. For each possible ordered anchor pair the smallest tail is sorted within equal weights. Keep the smallest such row. This makes no assumption on the remaining rows, which are subsequently ordered among themselves.
* For any two new rows $r,t$ no three of the seven points $(r_j,t_j)$ are collinear. Otherwise the corresponding three rows admit a combination vanishing at three positions and on three unused axes. The test compares slopes from the earliest index in each triple.
* Subtracting $r_i$ times the first row gives a seven-support word. Replace the vanishing entry by the extra axis norm, sort and minimize under scaling. It cannot improve the original list.

After five extensions the first support position and five extra axes provide the systematic block by row normalization. Orthogonality implies $AA^\dagger=-I$. MDS is equivalent to all square minors of $A$ nonzero by expanding systematic minors. Jacobi's identity therefore pairs size $j$ with size $6-j$ via $A^{-1}=-A^\dagger$. Every survivor is also checked directly through **all** sizes. The six patterns leave respectively 4, 0, 48, 0, 0, 0 presentations before the equivalence test.

## 2. Exhausting length eighteen

Let $\zeta$ be a primitive cube root in the field. Write
$$
 a(x)=\tfrac19\sum_{s\in\mathbb F_3^2} d_s\zeta^{s\cdot x}.
$$
Convolution diagonalization gives the condition $d_s d_{-qs}^{q}=-1$ (apply the adjoint kernel $\bar a(-x)$). All $d_s$ are nonzero. Use common unit scaling to set $d_0=b$, a fixed norm-minus-one element.

* At 11 each $d_s/b$ is an independent norm-one element, parameterized by its exponent modulo 12 in the norm-one group.
* At 13 each opposite pair is determined by one element of the full multiplicative group. For exponents modulo 168 the opposite is $-13u$. Take frequency indices 1,3,4,5.

Multiplying the spectrum by a character translates the kernel and permutes columns. Thus with modulus $N$ and $H=N/3$, the two basis exponents can be reduced to $[0,H)$. Linear changes of frequency coordinates are also simultaneous relabelings. Retain lexicographic minima under the 48 ordered bases followed by character reduction. The early test that every exponent modulo $H$ is at least the first is necessary since any nonzero frequency can be first. The program need not exhaust the larger equivalence group here.

Discard zeros and repeated ratios of translated rows by comparison with row zero. For minors of orders three and four simultaneous translation lets the row set contain zero. Jacobi again covers the remaining orders. The program independently checks orthogonality and all minors on each survivor. The numbers after basis reduction, after the two-by-two test and after MDS are respectively $(1017693,412375,25)$ and $(1879325,996268,199)$.

## 3. Exact orbit and stabilizer test

A monomial equivalence is a projectivity carrying one unordered set of generator columns onto the other, with column scalars restored. No repeated projective columns occur. Here is how to avoid testing $(2k)!$ permutations.

Contract the first $k-2$ points of a stored representative, obtaining $k+2$ distinct points in a projective line by MDS. For every ordered triple, map it to $\infty,0,1$ and sort the other affine coordinates. The determinant ratios in `Line` implement this map. Keep every triple in the index, even when keys coincide.

For a test code enumerate every possible image subset of size $k-2$, put it first, and use one fixed ordered triple of the remaining points. Every actual projectivity has a unique inverse triple in the stored index. Matching sorted keys gives a specific correspondence of all $k+2$ uncontracted points. Verify it back in the original dimension. Use the first $k$ matched points as axes and scale them so the next is all ones. These $k+1$ points determine a unique projectivity. The last uncontracted point is also matched since the induced quotient projectivity agrees on the triple and the line keys agree. More explicitly the frame map must first be checked to send the contracted set to its counterpart. This is exactly the sorted normalized remainder test, which compares the $k-2$ contracted points in the two frames. Once it passes, the map descends on the quotient and the last point is unique by distinctness there. Thus there are no false matches. Each projective automorphism is counted once by its image subset and inverse triple. The mask update enumerates consecutive masks of fixed population by moving the lowest movable one up and packing lower ones at the bottom.

A projectivity has $q^2-1$ linear lifts and each gives unique column scalars. For unitary monomial lifts, self-duality implies the diagonal of the multiplier norms preserves the code (apply the transformed Hermitian pairing). A diagonal preserving $[I|A]$ is scalar since every entry of $A$ is nonzero. Hence exactly $q+1$ lifts are norm preserving. This explains both orders in the table.

This classifies codes, without identifying their quantum states up to local unitaries. The length-eighteen search makes no claim for codes lacking the indicated presentation.
