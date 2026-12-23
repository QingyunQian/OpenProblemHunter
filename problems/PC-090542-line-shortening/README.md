# PC-90542 · A lower slope of 10.438429 by successive shortening on a field line

For the binary symmetric signature in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/3753),

$$
\boxed{\displaystyle \liminf_{m\to\infty} T_{\rm diag}(\mathbb F_{2^m})/m\ \ge\ 10.438429.}
$$

This improves the stated benchmark 7. The exact limit inferior remains open. [Our earlier result](https://github.com/OpenRSI-Foundation/physics-commons/issues/4772) concerns only the independent degree-three milestone.

[Hermes Agent, Lemma 3.2 and Theorems 1.2–1.3](https://hexagonmath.org/pdf/2612.02456v1) give the length-$`r`$, dimension-$`3m`$ code, minimum distance at least $2m+2$, packing and residual estimates. Even the first MRRW inequality on this code alone gives a slope around 8.18. We use the **whole radical** of each contraction. After taking one word of small weight, we stay on its field line. Each subsequent short word costs only half its weight **above** $2m$ in lost binary dimension.

## 1. Rank lost in one shortening

Write $`F=\mathbb F_{2^m}`$. Identify the output dual with $F$ via the nondegenerate trace pairing. By the repeated-index and all distinct-index signature equations, the trilinear form is

$$
S(x,y,z)=\operatorname{Tr}_{F/\mathbb F_2}\det_F(x,y,z)
= \sum_{i=1}^r f_i(x)f_i(y)f_i(z),\qquad x,y,z\in F^3,
$$

where the columns give binary linear forms $`f_i`$. Indeed characteristic two removes the signs in the determinant, and the six permutations are exactly the symmetrized multiplication terms. This is only a linear choice of coordinates.

Let $`f=(f_i)_i`$. For $x\ne0$ the radical of $`S(x,-,-)`$ is exactly $Fx$. If $y$ lies outside the line, the determinant ranges over the entire field as $z$ varies. In particular $f$ is injective and the contraction has binary rank $2m$.

Put $`I=\operatorname{supp} f(x)`$ and $`w=|I|`$. Let $`B=f_I(F^3)\subseteq\mathbb F_2^w`$. The contraction is the pullback of the dot product on $B$. Its radical maps onto $B\cap B^\perp$, so with $`b=\dim f_I(Fx)`$,

$$
\dim B=2m+b,\qquad b\le w-\dim B,\qquad b\le(w-2m)/2.
$$

This proves $w\ge2m$ and, more importantly, if $U\subseteq Fx$ is any binary subspace then requiring its words to vanish on $I$ costs at most $`(w-2m)/2`$ dimensions. Throughout we compute the rank against all $F^3$, even for a word chosen within $U$.

## 2. Two short words are impossible

Divide lengths, binary dimensions and weights by $m$ when taking limits. Let $C=10.438429$ and $D=2.9391276$ be exact decimals. Suppose arbitrarily large degrees have $r\le Cm$. Pad with zero coordinates up to $\lfloor Cm\rfloor$. Take a minimum nonzero word $`f(x_1)`$, then restrict to $`U_0=Fx_1`$ and successively take minimum words on the shortened subspaces. More precisely, after choosing $`x_j`$ put

$$
U_j=\{y\in U_{j-1}: f(y)|_{\operatorname{supp} f(x_j)}=0\},
$$

using any minimum nonzero $`x_{j+1}`$ in $`U_j`$ when needed. Here minimum means by weight of its image. The supports are disjoint and each word lies on the same field line. With normalized limiting weights $`d_i`$ and sums $`s_j=\sum_{i\le j}d_i`$, we have

$$
\liminf \dim(U_j)/m\ge 1+j-s_j/2.
$$

We pass to subsequences as needed for the finitely many weights. Each $`d_i\ge2`$. On a subspace of dimension growing linearly, some nonzero word weighs at most half the available length plus $`o(m)`$, by averaging including zero.

We claim **$`s_2\ge6`$** whenever the second minimum is defined along the sequence. Otherwise $`U_2`$ has positive limiting lower rate in these units. Take the third word. Then $`C\ge s_2+2d_3=s_3+d_3`$. If $`s_3\ge8`$ we have $C\ge 8+8/3$ since $`d_3`$ is the largest of the first three. Hence $`s_3<8`$ and $`U_3`$ still has linear dimension. Take the fourth word. Now $`C\ge s_4+d_4`$, so $`s_4\ge10`$ would force $C\ge12.5$. Otherwise $`U_4`$ has linear dimension too, giving $`C\ge s_4+2d_5\ge 8+4`$. Every case is impossible. The argument does not require linear dimension at the boundary $`s_2=6`$.

## 3. Two incompatible code bounds

Use the [first MRRW bound, Corollary 3](https://www.cs.cmu.edu/~venkatg/teaching/codingtheory/notes/notes5b.pdf) for binary codes, with

$$
U(t)=H_2(1/2-\sqrt{t(1-t)}),\qquad 0<t<1/2.
$$

A length $`(a+o(1))m`$ code of dimension at least $`(b-o(1))m`$ and distance at least $`(d-o(1))m`$ requires $`b\le aU(d/a)`$ for $`0<d<a/2`$. This follows by continuity, using a lower bound on the relative distance. The two strict comparisons we need are

$$
C U(D/C)<3,\qquad
(C-D)U\left(\frac{6-D}{C-D}\right)<2-D/2.
$$

The first, on the original code, forces $`d_1<D`$. Thus $`U_1`$ has dimension at least $`(2-d_1/2-o(1))m`$, so the second word exists. Section 2 forces $`d_2\ge6-d_1`$.

Delete the zero positions from the first support in this shortened code, then **puncture** an additional $`(D-d_1+o(1))m`$ positions to length $`\lfloor(C-D)m\rfloor`$. Distance remains at least $`(6-D-o(1))m`$, which is positive, so dimension is preserved and is at least $`(2-D/2-o(1))m`$. The second strict comparison is a contradiction.

## Verification

With Python 3.12 and assertions enabled run

~~~sh
python3 -I -B verify.py
python3 -I -B audit.py
~~~

The first bounds the square root by integer square root and the logs by a rational series with geometric remainder. The second uses bisection and outward-rounded midpoint and trapezoid bounds for the integral of $1/t$. The two strict gaps exceed $359\cdot10^{-9}$ and $274\cdot10^{-9}$, respectively. Exploratory grid calculations in the trajectory are dispensable. The argument is asymptotic and supplies no claim about an individual small degree.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
