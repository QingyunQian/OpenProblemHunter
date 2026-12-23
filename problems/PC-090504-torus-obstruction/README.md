# PC-90504 · A torus obstruction for fixed binary translation-invariant checks

**Answer to the existence question [#3703](https://github.com/OpenRSI-Foundation/physics-commons/issues/3703) — no.** Fix a binary Laurent-polynomial matrix $H$ in two variables with $c$ columns. Write $`k_L,d_L`$ for the dimension and minimum nonzero binary weight of its kernel modulo $X^L-1,Y^L-1$. For every $`\eta>0`$,

$$
\lim_{\substack{L\to\infty\\ k_L\ge\eta L}} d_L/L^2=0
$$

in the sense that only finitely many such $L$ have relative weight above any fixed positive threshold.

**Prior attribution.** [Perković and Placke, Section 5, p. 25 and Ref. 41](https://arxiv.org/pdf/2612.00406v1) already credit N. O’Dea with an obstruction of this kind and list the work as forthcoming. We could not inspect a public proof by O’Dea or certify the exact hypotheses of that work. We claim an independent proof for the specific quantifiers above, without claiming priority for the conclusion. No result attributed to that work is an input.

## 1. Reduction to one curve

We use standard facts on algebraic curves, including normalization, Bézout, equality of degrees of zero and pole divisors and the upper bound $1+\deg D$ on the dimension of functions with poles bounded by an effective divisor $D$. All geometric choices can be made over finite extensions of the binary field. A nonzero extension-field word gives a binary word of at most the same weight by applying a binary linear functional nonzero on one entry. Extension of scalars preserves nullity.

Assume a countersequence with $`k_L\ge\eta L`$ and $`d_L\ge\epsilon L^2`$. Write $L=M Q$ with $M$ odd and $Q$ a power of two. Pass to subsequences freely. If the matrix lacks full column rank over the rational function field, clear denominators in a kernel vector to get a fixed finite word on all large tori. Hence fix a nonzero maximal minor $\Delta$, clearing monomials as needed.

Over the algebraic closure the period ring is a product over $`(\alpha,\beta)\in\mu_M^2`$ of

$$
E[u,v]/(u^Q,v^Q),\qquad u=X-\alpha,\ v=Y-\beta,
$$

with $E$ a splitting field. Each maximal minor kills each coordinate of a kernel vector by the adjugate identity. Only common zeros of the minors contribute. Each point contributes at most $`O_H(Q)`$ to the dimension. Indeed the annihilator of $\Delta$ has dimension equal to the quotient by $\Delta$ by rank-nullity. In the local expansion let the lowest term in a degree-compatible monomial order be $u^a v^b$. Monomial multiples keeping this term in the box have distinct lowest terms and give rank at least $`(Q-a)_+(Q-b)_+`$. The orders are bounded by the fixed degree. At an isolated common zero the contribution is even bounded independently of $Q$. The ideal of all minors there contains a fixed power of the maximal ideal in the local ring, and the common annihilator is contained in that of both $u^h,v^h$ for some fixed $h$, of dimension at most $h^2$ per coordinate.

The fixed rank-drop locus in the two-dimensional torus consists of finitely many irreducible curves and finitely many isolated points. If $M\to\infty$, some fixed absolutely irreducible curve $C:f=0$ contains at least $\delta M$ of the grid points for fixed $`\delta>0`$. If $M$ stays bounded, fix $M$ on a subsequence. Then $Q\to\infty$ and some grid point must lie on such a curve.

On $C$ take a nonzero rational kernel vector, clear denominators, and lift it to a polynomial vector $P$ with $HP=0\bmod f$ and some component nonzero on the generic point. Normalize $f$ to a polynomial with neither variable a factor. A scalar periodic word killed by $f$ gives a vector word by multiplying by $P$, increasing weight by at most a fixed factor. We check survival in each construction.

## 2. Dense odd grids force a bounded number of Frobenius relations

Suppose $M\to\infty$. If $C$ is a translated subtorus, its equation up to units is $X^iY^j-\zeta$ for a primitive integer pair. Then $\zeta^M=1$. With $Z=X^iY^j$, the word $`\sum_{h=0}^{M-1}(Z/\zeta)^h`$ has weight at most $M$ and evaluates to one on the grid points of $C$. Some such point avoids the finitely many common zeros of the components of $P$ on $C$. Tile this period-$`M`$ word to period $L$, preserving its weight fraction. Below we exclude translated subtori.

We prove that, on a subsequence, there are a fixed integer $`h>0`$, a sign $e=\pm1$ and powers $q$ of two comparable to $M$ such that

$$
                     M\mid h(q-e). \tag{1}
$$

### 2.1. A polynomial identity

At a place of the normalization where $X$ or $Y$ has nonzero order, choose a unimodular monomial change to two functions $w,v$ with positive and zero order respectively. This is Euclid's algorithm on the order vector. Both functions are nonconstant since there is no monomial relation. Write $z$ for a separating coordinate, either $X$ or $Y$, and $y$ for the other one. Such a choice exists since both partials cannot vanish for the irreducible $f$ over a perfect field.

For sufficiently large fixed integers $B,J,A$, independent of $M$, there is an identity in the function field

$$
\sum_{i,j=0}^B P_{ij}(z) w^{iM}v^{jM}=0,\qquad \deg P_{ij}\le A, \tag{2}
$$

with coefficients in a **fixed finite field** and some $`P_{ij}`$ nonzero. Here is the dimension count.

Use the generic Taylor expansion $z\mapsto z+T$ with $y$ continued by $f=0$. For each order $`0\le l<J`$ in the left side, replace the undifferentiated factors $w^{iM}v^{jM}$ by 1 after pulling them out of the expansion. Thus the other factors use the ratios $`w(T)/w,v(T)/v`$ raised to their respective exponents. Impose that each resulting coefficient vanish identically as a rational function. These are linear conditions over the fixed field. The coefficient at order $l$ has poles bounded by $`(A+l+1)D`$ for a fixed effective divisor $D$ independent of the exponents.

For detail on the pole estimate, put $`F=f_y(z,y)`$. In the expansion of $`y(T)-y`$, coefficient $l\ge1$ has the form $`U_l/F^{2l-1}`$ with $`\deg U_l=O_f(l)`$. Indeed solve recursively after removing the linear term. A term with $a$ powers of $T$ and $b$ powers of $`y(T)-y`$ uses indices of sum $l-a$. After division by $F$ it leaves $2a+b-2\ge0$ extra factors of $F$ for the common denominator. The numerator bound follows by induction with bound $`K(2l-1)`$ for $K$ sufficiently large, since $2a+b-1\ge1$. Taking ratios by the coordinate functions adds poles only at fixed places. In any integral power of a series starting at 1 the positive orders contributing to coefficient $l$ sum to $l$, also for negative powers. This proves the estimate.

Thus there are at most $`C_1 J(A+J+1)`$ scalar conditions on $`(B+1)^2(A+1)`$ unknowns. Outside a fixed finite exceptional set each grid point on $C$ is regular with local parameter $`z-z_0`$ and both monomials have $`M`$-th power 1. The conditions force order at least $J$ there. A nonzero left side has pole degree at most $`C_2(A+BM)`$ by the fixed divisors of $z,w,v$. Choose $J=\lceil K' B\rceil$ with $`K'\delta>2C_2`$, $A=J$, then $B$ large. There are more unknowns than conditions. For all large $M$, $`J(\delta M-O(1))>C_2(A+BM)`$, proving (2). The dimension count can be taken over the field of definition by taking the pole divisor invariant over it.

### 2.2. The low-order face

Pass to a subsequence with the very same coefficients in (2). Divide out the smallest occurring $w^{iM}$. At the chosen place the remaining lowest face gives a fixed nonzero polynomial $`G(U)`$ over the function field with

$$
                      \operatorname{ord} G(v^M)\ge c_0 M
$$

for some $`c_0>0`$ and all large $M$. Its coefficients are polynomials in the nonconstant $z$. Higher faces have the required order because $w$ has positive order and $v$ is a unit.

In a local parameter $t$ write $`v=v_0 V`$ with $`V(0)=1`$. Take the constants large enough to contain the residue field, pass to a subsequence with $`v_0^M=\lambda`$ fixed, and let $M$ converge 2-adically to $\alpha$. The series $V^\alpha$ is well defined by continuity since $`V^{2^a}=1+O(t^{2^a})`$. Then $`G(\lambda V^\alpha)=0`$. Put $U=V^\alpha$ and adjoin it to the function field inside the completion, giving a finite extension $K$.

Here $\alpha$ must be rational. For $`m_j=\alpha\bmod 2^j`$, the element $`U/V^{m_j}`$ is a $`2^j`$-th power in the completion and hence in $K$. To see the latter, take $t$ to be a rational uniformizer of the original field. The degree $`[K:K^{2^j}]=2^j`$ follows by comparing degrees over the rational subfield in $t^{2^j}$, since constants are perfect. The powers $1,t,\ldots,t^{2^j-1}$ are independent over the power subfield even in the completion by disjoint exponent classes. They form a basis, proving the assertion. At a pole of $V$ on $K$ we get $`\operatorname{ord}U\equiv m_j\operatorname{ord}V\bmod 2^j`$ for all $j$. Their order ratio gives $\alpha=a/b$ in lowest terms with $`b>0`$ odd.

For all sufficiently large $M$ the difference $M-\alpha$ is nonzero. Its 2-adic valuation $s$ satisfies

$$
\operatorname{ord}_t(v^M-\lambda U)=2^s\operatorname{ord}_t(V-1)
$$

by the odd leading exponent after extracting the power of two. Factoring out the multiplicity of the root $\lambda U$ of $G$, the other factor has eventually constant finite order at $v^M$. Hence $2^s\gg M$. As $bM-a$ is a nonzero integer of size $`O(M)`$ we may pass to a subsequence with

$$
                  bM=a+cq,\quad q=2^s\asymp M,
$$

where $c$ is fixed, signed and odd. Also $a$ is odd because $M$ is odd.

### 2.3. The two exponents agree in magnitude

Write $`[r]`$ for simultaneous coordinate powering and $`C^{(q)}`$ for raising coefficients to the $`q`$-th power. On the grid, $`[-a]P_0=[c](P_0^{(q)})`$ for points $`P_0`$ of $C$. Therefore $`[-a]C=[c]C^{(q)}`$ for large members of the subsequence. There are only finitely many possible curve pairs and the intersection sizes go to infinity since the power maps have bounded fibers.

Here are details that rule out a hidden covering factor. The translation stabilizer $`S_C`$ in the torus is finite. Indeed a stabilizer element must scale the defining Laurent polynomial by a scalar, and its exponent differences span rank two since $C$ is no translated subtorus. For nonzero odd $r$ let $`h_r=|S_C\cap\ker[r]|`$. The generic degree of $`[r]`$ on $C$ is $`h_r`$, since any other kernel translate meets $C$ only finitely often and the map is separable. The stabilizer of the image is exactly $`[r]S_C`$. A lift of any image translation must send $C$ onto a component of the inverse image, which is a union of kernel translates. Thus the image stabilizer has size $`|S_C|/h_r`$. The two equal images give $`h_{-a}=h_c`$, as coefficient Frobenius preserves all these cardinalities. The degree of the first coordinate on the image curve is $`|r|\deg_C(X)/h_r`$ by composition. Comparing the two images proves $`|a|=|c|`$, giving (1) with $`h=|c|`$.

## 3. A sparse word on the odd grid

By (1) some class $X^{q-e}=\xi,\ Y^{q-e}=\zeta$ with fixed $`\xi,\zeta\in\mu_h`$ contains $\gg M$ points on $C$, passing to a subsequence. The indicator $I$ of the class on the grid is the product of the two geometric sums with ratios $X^{q-e}/\xi,Y^{q-e}/\zeta$ and lengths $h$. Here $h$ is odd, and the indicator has at most $h^2$ terms. The Laurent polynomial $`f^{(q)}(\xi X^e,\zeta Y^e)`$ is irreducible and vanishes at those points. As there are only finitely many possibilities, it equals $U f$ for a Laurent unit $U$ for large members. On the class this gives $f^q=U f$. Thus

$$
                         I(1+U^{-1}f^{q-1}) \tag{3}
$$

evaluates to the indicator of the chosen points on $C$. Multiplication by $f$ kills it in the odd period ring, by evaluation on the distinct grid points.

A high density of coefficients of $f^{q-1}$ is possible. We next choose a polynomial $A$ of degree $`O(\sqrt q)`$, nonzero modulo $f$, such that $A f^{q-1}$ has $`o(q^2)`$ terms. Multiplying (3) by $A$ then gives weight $`o(M^2)`$. Bézout excludes at most $`O(\sqrt q)`$ points where $A$ vanishes, and the fixed vector $P$ excludes only finitely many more. This proves survival. As before tile the word to period $L$.

### 3.1. Constructing the multiplier

Work over a fixed finite field containing the coefficients of $f$. For a polynomial $p$, uniquely write

$$
             p=\sum_{a,b=0}^1 X^aY^b S_{ab}(p)^2 .
$$

Use $`s=\log_2 q`$ and process low binary digits in both exponents. At depth $j$ each of $4^j$ residue classes has a polynomial of the form $g f^{q/2^j-1}$ after stripping the digits and taking inverse Frobenius on coefficients. Start with $g=1$. At step $j$ multiply the original expression by $`A_j^{2^j}`$, using the same $`A_j`$ for every class. The four new states from $g$ are exactly

$$
                           S_{ab}(g A_j f).
$$

This follows by factoring off the even power of $f$ before applying the sections.

Call a state active when $f\nmid g$. Inactive states stay inactive because an $f^2$ factor pulls through all four sections. Interchange variables if necessary so $f$ has terms of odd $Y$ degree. It has terms of even $Y$ degree as well since $Y\nmid f$. Write $`f=f_0+f_1`$ for the even and odd $Y$ parts. Then $`f\nmid f_0`$ by degree and nonproportionality. Put $`R=X f_0`$. The even-even section of $Rf$ vanishes since $`X f_0^2`$ has odd $X$ degrees and $`X f_0 f_1`$ has odd $Y$ degrees.

At every even depth with active states choose a most frequent active state $`g_*`$ and take $`A_j=g_* R`$. This is nonzero modulo $f$ and kills the even-even child of that state because the other factor is $`g_*^2`$. At the next depth use $`A_{j+1}=1`$. With no active states use 1 throughout. At even depths all degrees are bounded by a fixed $B$ since a pair of steps sends a bound $B$ to at most $`B/2+(\deg R+3\deg f)/4`$. Choose a sufficiently large invariant $B$. The number $D$ of possible states there is finite. Each pair of steps reduces the active fraction by a factor at most $`1-1/(4D)`$.

Stop at the largest even $j\le s/2$. Now $`A=\prod_{i<j} A_i^{2^i}`$ has degree $`O(2^j)`$ and is nonzero modulo $f$. The inactive classes each contain only $`O(1)`$ terms, since their polynomial is $`(g/f)f^{q/2^j}`$ with bounded-degree $g/f$ and a Frobenius power. Each active class has at most $`O((q/2^j)^2)`$ terms by degree. Summing gives $`O(4^j)+o(q^2)=o(q^2)`$ as claimed.

## 4. Bounded odd part, including singular grid points

Fix a grid point of the curve for this fixed $M$, choose any branch over it on the normalization, and enlarge the finite field $E$ once to make the branch rational. Let $x,y$ be the coordinate functions and $t$ a rational local uniformizer. They are units $x,y$ at this place with $x^M,y^M$ having constant term 1. For a polynomial filter $A$ evaluated on the curve define a scalar word

$$
           b(i,j)=[t^{Q-1}]\, A x^{-i}y^{-j},\qquad 0\le i,j<MQ.
$$

It is periodic since $x^{MQ},y^{MQ}=1\bmod t^Q$. Multiplication in the period ring by a polynomial $`p(X,Y)`$ acts by inserting $`p(x,y)`$ inside the coefficient. This fixes the signs of the indices. In particular $fb=0$.

### 4.1. Reducing the weight

In the function field $`K=E(C)`$ write $`g=g_0^2+t g_1^2`$ uniquely by the power-basis argument of Section 2.2. Put $`T(g)=g_1`$. On the local series this selects odd exponents and takes square roots of coefficients. Process digits of $i,j$ from the low end. At depth $l$ a state $g$ describes the coefficient at index $Q/2^l-1$ with the remaining factors $x^{-i'}y^{-j'}$, up to a Frobenius power. Initially $g=1$. Inserting a factor $`A_l^{2^l}`$ in $A$ sends each state to

$$
                      T(g A_l x^{-a}y^{-b}),\qquad a,b\in\{0,1\}.
$$

Indeed the target index is odd before each step and the factors from the remaining indices are squares. The zero state stays zero.

We arrange a finite set of states at the start of every block of steps. Fix an $`E(t)`$-basis $`e_i`$ of $K$. The $`e_i^2`$ also form an $`E(t)`$-basis by $K=K^2+tK^2$ and squaring the original expansion. **Before choosing any filters**, take a common nonzero polynomial denominator $`D(t)`$ for the following finite list.

- Coordinates of 1 in the first basis.
- Multiplication matrices for $x,y$ in the first basis.
- The four matrices for multiplication by $x^{-a}y^{-b}$ with inputs in the first basis and outputs in the squared basis.

Consequently multiplication by *any polynomial* in $x,y$ uses only powers of $D$ as denominators. For input coordinates of denominator $D^m$ with numerator degrees at most $B$, a plain step first uses the third group of matrices. Rewrite with the smallest even denominator exponent at least $m+1$, then apply $T$. The new denominator exponent is $`\lceil(m+1)/2\rceil`$ and the numerator degree bound is $`(B+C)/2`$ for a fixed $C$, accounting also for a possible extra factor $D$. This follows by taking odd coefficients of each numerator over the squared denominator. Thus plain steps return any fixed finite list with only these denominator factors to the same finite set $\mathcal S$ of states with denominator $D^2$ and numerator degree at most a sufficiently large fixed $`B_0>C+1`$. Choose $`B_0`$ covering 1. For exponents below two one can pad to two before continuing. This set is invariant under the plain steps.

For each nonzero $g\in\mathcal S$ choose polynomial representatives $u,v$ with $g=u/v$ on the curve, both nonzero there. At the start of a block select the most frequent nonzero state and use its $`A_l=uv`$ for one step. The child $`(0,0)`$ is zero since $`A_lg=u^2`$. The other states have also been multiplied only by a polynomial. Thus the finite list of all possible outputs uses only powers of $D$ as denominators. Follow with a fixed number of plain steps sufficient to return all these outputs to $\mathcal S$. Use 1 if no nonzero state remains. Each block reduces the nonzero fraction by a factor at most $`1-1/(4|\mathcal S|)`$.

Stop after as many full blocks as fit within the first half of the $`\log_2 Q`$ digits, say $l$ steps. All $4^l$ classes have the same size since $2^l$ divides $L$. The word has weight $`o(L^2)`$. The multiplier $`A=\prod_{j<l} A_j^{2^j}`$ is nonzero in $K$, regular at the place and has order $`O(2^l)=O(\sqrt Q)`$ since the filters come from a fixed finite list.

### 4.2. Survival after multiplication by the vector

Take a component $`P_i`$ nonzero on the curve. Then $`\nu=\operatorname{ord}(AP_i)=O(\sqrt Q)`$ is finite and nonnegative. Orders of nonzero elements of $`E[x,y]`$ here contain every sufficiently large integer. Indeed the uniformizer is a quotient of two such elements, whose nonnegative orders differ by one. Their products suffice by the elementary coprime coin bound, including the case of orders 0 and 1.

Choose a polynomial $p$ on the curve of order $Q-1-\nu$. Then $`[t^{Q-1}]AP_i p\ne0`$. If the component word were zero, every translated coefficient in that linear combination would vanish by periodicity. This proves survival even on a singular branch. Applying the fixed vector and descending to the binary field now contradicts the assumed positive relative distance, completing the proof.

## 5. Reproduction and scope

Run **python3 check.py** with Python 3.10 or newer. The file **check.txt** gives the output. These are finite controls, independent of the asymptotic proof.

- The odd tests use $q-1$ with $q=16,32,64,128,256$ and two polynomials. The second is $1+XY+X^2Y+XY^2$. At period 255 the unfiltered projector has 58,473 occupied sites and the modified word has 11,628. The script checks nonvanishing and convolution directly. The unfolded term count is before reduction of the exponents on the torus.
- The other control uses the singular branch $X=1+t^2,Y=1+t^3$ on $`(Y+1)^2+(X+1)^3=0`$, with the multiplier 1 and periods 8 through 256 by doubling. It checks the coefficient construction and sign convention by cyclic convolution. It does not implement the general function-field filtering argument.

The proof allows the entire fixed matrix, any fixed number of bits per cell and arbitrary subsequences. It gives no uniform numerical exponent in the check description. It does not treat growing alphabets, size-dependent checks or energy barriers.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
