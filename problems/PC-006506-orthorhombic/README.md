# PC-6506 | A body-centered orthorhombic phase for steep Mie potentials

Use the normalization of the question, for which the well has depth one at distance one. We find an intermediate phase for a whole two-parameter regime.

**Theorem.** Let $I$ be any compact subinterval of $(1/\sqrt2,3/4)$. For all real $n>m\ge M(I)$ and $V\in I$ there is a unique minimizing Bravais class. It is **body-centered orthorhombic**, with point group exactly the independent changes of three axial signs. Its conventional squared axis lengths are, in some order,

$$
 1,\quad 2-2t,\quad 1+2t,\qquad
 V^2=\tfrac12+\tfrac12 t-t^2,\quad 0<t<1/4,
$$

up to errors $O_I(e^{-c_I m}/n)$. Its energy is $-5+O_I(e^{-c_I m})$. In particular the phase is distinct from FCC, body-centered tetragonal and simple hexagonal. No separation between $m,n$ and no upper bound on $n/m$ is required. For instance one may take $V=\sqrt{35}/8$ and $t=1/8$.

For the conjectural general phase diagram see [Bétermin, Šamaj and Travěnec](https://arxiv.org/abs/2107.14020) and the discussion of Conjecture 1 in [Luo and Wei](https://arxiv.org/pdf/2611.19696). The latter report an intervening tetragonal phase for the classical exponents. Our argument is independent of their estimates and of the pure Epstein problem. We determine a new region of the phase diagram, without claiming its exact finite-exponent boundary or a classification at smaller exponents.

## 1. Five contacts determine the limiting geometry

Count opposite pairs once. Among lattices of minimum distance at least one and volume $V\in I$, at most five pairs have length one. Equality determines a unique lattice.

To prove this, suppose there are at least five pairs. They span space since the planar angular separation is at least $60^\circ$. Any three independent unit vectors form a basis by Hadamard's inequality, as their determinant is an integer multiple of $V>1/2$ and at most one. In such a basis every unit vector has entries $0,\pm1$, by replacing one basis column at a time. Among the extra vectors at most one pair has all entries nonzero. Indeed two distinct such pairs have representatives differing in one sign, so the distance between these representatives is two. Unit vectors at distance two are antipodes. Therefore some pair is a sum or difference of two basis vectors. Choosing signs, we have unit vectors $a,b,b-a$ with $a\cdot b=1/2$.

The triangular plane they generate is primitive, by completing $a,b$ with a unit vector outside. Consecutive planes have spacing $h=2V/\sqrt3>\sqrt{2/3}$. Any other unit pair can be oriented into the first positive plane. Its horizontal coordinates lie on a circle of radius $\sqrt{1-h^2}<1/\sqrt3$. Three points on this circle would have some chord shorter than one. The two required points differ by a unit triangular vector, since their distance is less than $2/\sqrt3$ and the next planar length is $\sqrt3$. Relabel the planar pair so that these extra points are $c,c-a$, and take a triangular neighbor $b$ with $a\cdot b=1/2$ as before. Then $a\cdot c=1/2$. Put $t=b\cdot c$. The basis determinant gives the displayed volume equation, and replacing $b$ by $a-b$ exchanges its two roots. Choose the smaller one.

Conversely put $u=b-c$, $v=b+c-a$. The three mutually perpendicular axes $a,u,v$ have the squared lengths displayed in the theorem, and $b=(a+u+v)/2$. The lattice consists of the rectangular sublattice plus its body-center translate. In the first coset just the pair $\pm a$ has length one, in the other precisely the eight signed half-diagonals do. This proves existence and uniqueness. On $I$ all further lengths have a uniform gap above one.

## 2. Why minimizing shapes must approach this lattice

For a pair at log length $s$ set $d=n-m>0$ and

$$
 f(s)=\frac{m e^{-ns}-n e^{-ms}}{n-m}
 =-e^{-ms}\left(1+m\int_0^s e^{-du}\,du\right).
$$

It has minimum $-1$. For $s\ge0$, $|f(s)|\le (1+ms)e^{-ms}$. For $s<0$, $f(s)\ge e^{-ms}(m|s|-1)$. We give the argument for $m\ge 8$, which suffices.

If the shortest length is $\ell$, the number of vectors in a ball of radius $R$ is at most $(1+2R/\ell)^3$ by disjoint balls. Thus all negative contributions together have magnitude $O(1+\ell^{-3})$, using the bound one below unit length and dyadic shells at and above one. For $\ell$ sufficiently small the single shortest pair dominates this by the preceding lower bound. Consequently sublevel sets below $-5$ have a uniform positive lower bound on the minimum length, and are compact modulo basis and rotation by lattice compactness at bounded covolume bounded away from zero. Existence follows by continuity of the absolutely convergent sum since Section 1 gives a competitor of energy strictly below $-5$.

Consider a sequence of minimizers with $m\to\infty$. Pass to convergent bases and a limiting volume in $I$. No limiting length is below one, since it would contribute diverging positive energy. Terms whose limiting lengths exceed one disappear, by the uniform summable bound from the shell estimate (equivalently use the uniform lower singular value of the convergent bases). Each limiting unit pair contributes at worst $-1$. Comparison with Section 1 forces at least five such pairs. We have proved uniform localization near the described family, by subsequences, even if $n-m$ tends to zero.

## 3. Exact symmetry for large finite exponents

Use as coordinates the five log lengths of

$$a,\ b,\ b-a,\ c,\ c-a.$$

Their squares in ordinary lengths specify the Gram diagonal and the two entries involving $a$. The volume equation specifies the last entry smoothly near the smaller root since $\partial_t\det G=1/2-2t$ there. Compactness gives a uniform small chart on $I$, with the contact lattice at the origin. Near any limiting minimizer we can use a basis of this kind by the preceding classification.

The energy in this chart is $\sum_{i=1}^5 f(s_i)+R(s)$, with $\|R\|_{C^2}=O_I(e^{-\gamma m})$ for some $\gamma>0$. Indeed log lengths of the remaining vectors are bounded below by a fixed positive $\sigma$ and grow as $\log|z|+O(1)$ in integer coordinates $z$. Their first two shape derivatives are bounded uniformly by positive definiteness and smoothness of the Gram matrices. In the scalar integral expression for $f$, differentiation twice introduces only powers of $m$, factors bounded by $1+s$, and terms involving $d e^{-ds}$ bounded by $1/(e\sigma)$. Factor off an exponential using $s\ge\sigma$, retaining a summable $e^{-4s}$, and absorb polynomial factors in $m$ by reducing $\gamma$.

At a minimizer every $|f'(s_i)|$ is therefore exponentially small. Here

$$
 f'(s)=\frac{mn}{d}e^{-ms}(1-e^{-ds}).
$$

For negative $s$, $|f'(s)|\ge mn|s|$. For positive $s$, $f'(s)\ge(m/2)e^{-ms}\min(1,ns)$, using $1-e^{-u}\ge\min(1,u)/2$ and $d<n$. Localization lets us take $s_i<\gamma/2$ for every minimizer. It follows that $n|s_i|=O_I(e^{-c_I m})$. On a box $n|s_i|\le1/8$ we have

$$
 \frac{f''(s)}{mn}=e^{-ms}\left(e^{-ds}-\frac m d(1-e^{-ds})\right)\ge\frac12
$$

by $|ds|,|ms|\le1/8$. The tail Hessian cannot spoil strict convexity there. All global minimizers are thus represented by one point in the chart. The squared-axis estimate follows by smoothness, and the energy estimate follows from $f\ge-1$ and comparison at zero.

Each sign change of the three limiting axes acts by an integral basis change and permutes the five unoriented short pairs. Acting on the nearby minimizing Gram matrix gives another minimizing point in the same chart, since the basis change fixes the limiting Gram matrix. Uniqueness forces invariance. Thus the *actual* vectors $a,b-c,b+c-a$ are perpendicular. Their lengths stay distinct on the chosen compact interval. To exclude accidental extra symmetry, the set of five short pairs is separated from all others. Among these pairs $a$ alone belongs to two triples admitting a signed relation of the form $x+y=z$, as seen directly from the five basis expressions. Hence its line is preserved. Projecting the other eight vectors orthogonally to its complement gives the four corners of a nonsquare rectangle. Its symmetry permits only the two independent planar sign changes, proving the point-group claim.

## Scope of verification

This proof is analytic. The exponent threshold and decay constants are existential and uniform on each chosen compact subinterval. The separate Lean task for a tetragonal phase near $(12,6)$ does not test this theorem.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text under CC BY 4.0. Third-party materials retain their original terms.
