# PC-91696 · Exactly 99 rays unbiased to a standard triple in dimension eleven

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Are all complete sets of mutually unbiased measurement bases in dimension eleven equivalent?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091696/)

**Partial result**

A standard triple in dimension eleven has precisely the 99 rays of the other nine standard bases as common unbiased rays. Its completion is unique. The proof uses a bidegree (4,3) rank certificate verified independently modulo 23 and 89 with the same integer algorithm.

This leaves open complete families containing no triple unitarily equivalent to a standard one. The modular calculation is a one-sided rank certificate over the complex numbers. It does not discretize vector phases.

## Reduction of the triple

Label the computational basis by $\infty$. The diagonal quadratic phase gates translate finite labels and fix infinity. The Fourier transform exchanges zero with infinity and takes $a\ne0$ to $-1/(4a)$ by completing the square. Relabelling coordinates by multiplication scales the finite labels by squares. Conjugation changes their signs. As $-1$ is nonsquare modulo eleven, these operations take any standard triple to $\infty,0,1$ by moving the first two and then scaling the third. Conjugation is used only as a bijection of the classification problem. Undoing the transformation returns the original standard set.

## Linear relations in a polynomial ring

Use independent homogeneous variables $x_i,y_i$ for $i\in\mathbb F_{11}$. For a common unbiased unit vector substitute its coordinates and their conjugates, respectively. For each nonzero pair $(u,v)$ on the three lines $u=0$, $v=0$, $v=-2u$, impose
$$
F_{uv}=\sum_i \zeta^{vi}x_{i+u}y_i=0 .
$$
These are necessary by discrete Fourier transform of the probabilities within each basis. In a chirp basis of label $a$ the coefficient of separation $u$ is proportional to $F_{u,-2au}$. No phase assumption has been made.

Let $H_{d,e}$ be the dimension of the bidegree $(d,e)$ polynomial space modulo the multiples of these thirty equations. The key computed bound is
$$
H_{4,3}\le99 .
$$

## Why this rank suffices

The 99 known rays are common zeros by ordinary quadratic Gauss sums (squaring the modulus and summing over the base index kills every nonzero separation). Their evaluation functionals are independent already at $(2,2)$. On the ray with coordinates $\zeta^{a i^2+ji}/\sqrt{11}$,
$F_{u,-2au}=\zeta^{au^2+ju}$
and the same form vanishes at all other slopes if $u\ne0$. Products of two such forms with both shifts nonzero give every Fourier character in $j$, supported on just this slope, since their sum can be arbitrary. Thus there are interpolators for the 99 points.

Multiplying by powers of $x_0,y_0$ keeps independence in larger bidegrees. If an extra ray existed, evaluation there at $(4,3)$ would be a linear combination of known evaluations. For each known point take its $(2,2)$ interpolator times a linear form in $x$ vanishing at the extra ray and nonzero at that point, then multiply by $x_0y_0$. This forces the corresponding coefficient to vanish. Yet $x_0^4 y_0^3$ is nonzero at the extra ray by flatness. This contradicts the computed bound. Finally two rays of different remaining bases are never orthogonal, so orthonormal completion forces precisely the nine bases claimed.

## Reproducible dimension certificate

The supplied C++17 program works in the dual space. Coefficients are cyclotomic integers. Reduction by $\zeta\mapsto 2$ modulo either prime is valid since $2^{11}-1=23\cdot89$. Rank after reduction is a lower bound on characteristic-zero rank by minors, so quotient dimension gives an upper bound. There is no assumption about lifting individual solutions.

1. Give a monomial weight $\sum i_x-\sum i_y$ modulo eleven. Translation $T$ adds one to every index. At $(3,3)$ it preserves weight and every orbit has length eleven. Choose the lexicographically smallest sorted index pair in each orbit. On functionals satisfying $f(Tm)=2^b f(m)$ only representative values are needed. All eleven eigenspaces split because the characteristic differs from eleven. Each weight and translation character has 676 columns.
2. For every selected $F_{uv}$ multiply by every representative at $(2,2)$ of weight $a-u$ for the target weight $a$. Each product gives one row by evaluating its eleven terms using the above translation rule. Translated multipliers add no restrictions since $TF_{uv}$ is scalar times $F_{uv}$. There are 1080 rows per block. Row reduction and back substitution give dual bases. The printed nullities sum to 225.
3. To represent a weight-zero functional at $(4,3)$, fix a distinguished extra $x_j$. On the remaining monomials of weight $a$ this forces $j=-a$. Hence start with one copy of each preceding dual basis vector, giving 225 unknowns across the sectors. For a monomial $m$ in that sector, the table entry for $(m,x_{-a})$ is its evaluation on these basis vectors. The code puts the distinguished index in slot 3 counting from zero, so the first three indices are sorted and the last three encode $y$. Equate these rows after swapping the distinguished index with each of the other three and sorting those three. Missing rows have zero evaluation. This precisely imposes independence of the choice of distinguished variable. Every required multiple is tested because a multiplier of bidegree $(3,2)$ factors off an $x$ on each monomial. The resulting dimension is nine.
4. At $(4,3)$ translation increases weight by one and preserves the ideal. All eleven weight spaces have dimension nine over the test fields.

The calculations use nonnegative delayed modular reduction. Even with modulus 89 a pivot column accumulates at most $11\cdot88+676\cdot88^2$ before normalization and multiplication by at most 88. The second reduction has only 225 columns. These and the back-substitution sums fit signed 32-bit integers. No tolerances enter.

## Prior work on this problem

None

## Sources

[Official statement for PC-91696](https://openrsi.foundation/openrsi-physics/commons/p/PC-091696/)

- [arXiv 2612.23626](https://arxiv.org/abs/2612.23626)
- [arXiv 1004.3348](https://arxiv.org/abs/1004.3348)
- [arXiv 1907.02469](https://arxiv.org/abs/1907.02469)
- [arXiv 2610.12180](https://arxiv.org/abs/2610.12180)
