# Exponential spacing accuracy through all but O(L log L) levels of the square-lattice cross tower

A uniform bound for the entire range with at least $`C_\mu L\log L`$ uncovered sites, including densities approaching close packing.

I bound the deviation from the prescribed affine spectrum by $`C J\exp(-c_\mu L)`$ simultaneously up to this threshold. The proof uses a uniform $`2^{24}`$ bound on covering multiplicities and a local repacking argument costing the exponential of a perimeter times a logarithm. The number of uncontrolled levels is subextensive.

## Statement and normalization

Write $`V=L^2`$, $`h_p=V-5p`$ and $`W_p=(Q^+)^p|0\rangle/p!`$. For fixed $`\mu>0`$ there are $`C_\mu,c_\mu>0`$ such that for all sufficiently large $`L`$,

```math
\max_{p:\ W_p\ne0,\ h_p\ge C_\mu L\log L}
|E_p-E_0-p(E_1-E_0)|\le J e^{-c_\mu L}.
```

No translation invariance of $`H`$ or restriction on the cardinalities of its supports is needed. By deleting tiles the nonempty levels form an interval. Its length is of order $`V`$, by taking centers of one color $`x+2y\bmod 5`$ away from a one-site boundary strip. At most $`O_\mu(L\log L)`$ levels are left out.

A packing is a set of centers with disjoint crosses. Its occupied set gives a computational word. Every packing contributes once to $`W_p`$, including multiple packings yielding the same word. Let $`A_p`$ count the packings.

## A uniform multiplicity lemma

Let $`X,Y`$ be the commuting unit shifts. Put $`F=1+X+X^{-1}+Y+Y^{-1}`$. Two indicator vectors of centers giving the same occupied set have difference $`z`$ with entries $`0,\pm1`$ and $`Fz=0`$. Reduce $`F^7z=0`$ modulo seven. Frobenius implies

```math
(1+X^7+X^{-7}+Y^7+Y^{-7})z=0\pmod 7 .
```

Each entry has magnitude at most five, hence the equality holds over the integers. In a common Fourier mode put $`s=x+x^{-1}`$ and $`t=y+y^{-1}`$ for the shift eigenvalues. We need $`t=-1-s`$ and

```math
1+D_7(s)+D_7(-1-s)=0,\qquad D_j(x+x^{-1})=x^j+x^{-j}.
```

The recursion $`D_{j+1}=sD_j-D_{j-1}`$ gives degree six and leading coefficient $`-7`$ for the eliminant. There are at most six choices for $`s`$ and at most two each for $`x,y`$. All differences lie in a common subspace of dimension at most 24. Some at most 24 coordinate projections are jointly injective on this subspace by row rank. A binary vector in a translate is determined by these bits. Thus

```math
A_p\le\|W_p\|^2\le 2^{24}A_p .
```

The same multiplicity bound applies to any proposed set of covered cells on the full torus, including a subset covered by deleted tiles alone.

## Two islands by local repacking

Fix $`p\ge2`$ in the stated range. Choose $`q`$ among $`p-2,p-1,p`$ maximizing $`A_q`$. Write $`h=h_p`$ and let $`R`$ be the least power of two at least $`400V/h`$. It is at most $`800V/h`$, hence less than $`L/16`$ for large $`L`$ in the range considered. We prove that for a fixed pair of centers at graph distance at least $`L/3`$, the number $`M`$ of exterior packings of $`p-2`$ crosses leaving both centered five-by-five boxes empty satisfies

```math
M\ge A_q\exp[-C(\log L+R\log(R+1))]
```

with an absolute $`C`$.

Start from any packing counted in $`A_q`$. A translated square of side $`R`$ has at least $`400R`$ holes by averaging since $`h_q\ge h`$. Descend through dyadic children whenever a child of side $`r'`$ has at least $`400r'`$ holes. The final square $`S`$ of side $`r`$ has between $`400r`$ and $`800r`$ holes, since none of its four children qualifies. In particular $`r\ge400`$.

Center the first box at a middle site of $`S`$, the other a horizontal shift of $`\lfloor L/2\rfloor`$ away. Delete every tile meeting $`S`$ or the second box. The number $`D`$ deleted satisfies

```math
D\le (r^2-400r)/5+4r+49.
```

Indeed tiles contained in the square consume five covered sites each. A crossing tile meets a boundary cell of the square and tiles are disjoint. The far box costs at most 49 by the enlarged square of possible centers. No positive lower bound on $`D`$ is needed.

Fill inside $`S`$ with crosses fully contained in it avoiding the first box. There is capacity at least $`(r-2)^2/5-49`$ by choosing the largest color class of the interior and discarding centers near the first box. Equal colors cannot have nonzero separation of Manhattan norm at most two. The capacity exceeds $`D+2`$. We need exactly $`D+p-2-q`$ new tiles. If this is negative, delete at most two additional surviving tiles anywhere so that the new required count is zero. There are enough because $`q-D>p-2\ge0`$ in this case. Record their centers separately. Choose all new tiles by a deterministic ordering. The resulting exterior has size $`p-2`$ and leaves the two boxes vacant.

Here is the preimage count, which is important for dilute holes. Record the square, the number inserted, and any extra deletions, using $`O(\log L)`$ bits. From the exterior remove the deterministic inserts. The old tiles meeting $`S`$ covered all but at most $`800r`$ sites of $`S`$, and any of their outside cells lie within distance two. Thus their covered set is specified by $`O(r\log(r+1))`$ bits including the outside collar. The far box contributes a constant number of bits. The multiplicity lemma costs at most another 24 bits to recover the deleted tiles from their union. This reconstructs the original packing. Pigeonholing the square and hence the two boxes (at most polynomially many choices) proves the claimed bound. The count would be much worse if we stored every center in $`S`$.

## Coherent testing of the eigenvector equations

For this fixed pair let $`w`$ be the sum of exterior computational words counted with their packing multiplicities. Thus $`\|w\|^2\ge M`$. For $`a,b\in\{0,1\}`$ let $`v_{ab}`$ be $`w`$ tensored with the indicated empty or single-cross patterns in the boxes. Exactly

```math
\langle v_{ab}|W_{p-2+a+b}\rangle=\|w\|^2 .
```

Indeed the ring of zeroes isolates a present cross. A connected covering tile cannot exit the box from the central pattern without occupying a zero, and the only tile contained in that pattern is the specified cross. This reasoning also gives a **single-box** identity. After contracting on one box with its specified pattern, the remaining vector depends only on the number of tiles left to place outside that box.

Multiply each eigenvector equation by its corresponding bra and take the alternating sum in the two switches. Every term $`h_X`$ missing one of the boxes cancels exactly by that single-box identity. This works even when $`h_X`$ changes the number of excited qubits. For terms meeting both boxes, the diameter is at least $`L/3`$ for large $`L`$ by the chosen displacement. Summing the given interaction bound over the first box costs at most $`25J e^{-\mu L/3}`$. Cauchy–Schwarz now gives

```math
|E_p-2E_{p-1}+E_{p-2}|
\le100 J e^{-\mu L/3}
\frac{\max_{j=p-2,p-1,p}\|W_j\|}{\|w\|}
\le 100\cdot 2^{12} J
\exp[-\mu L/3+C'(\log L+R\log(R+1))].
```

Testing on a single exterior word would generally lose an exponential in the volume. The common exterior sum is what keeps the estimate useful.

Finally $`R\le800L/(C_\mu\log L)`$ throughout this range. Choosing $`C_\mu`$ sufficiently large makes the positive exponent at most $`\mu L/6`$ for large $`L`$. Sum the second differences twice from zero. The factor at most $`L^4`$ is absorbed into the exponential, for example with $`c_\mu=\mu/12`$ eventually. The argument does not require an assumption about the actual maximal packing number. It fails when too few holes are available to guarantee a cheap repacking square.

## Context and sources

O'Dea et al. prove strict locality in Corollary 2 and discuss exponentially suppressed tails on p. 16 of arXiv:2601.14206. I treat such tails by a coherent sum of exterior tests, with explicit control of the cost of two distant switchable crosses.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3781) · [arXiv 2601.14206](https://arxiv.org/abs/2601.14206)
