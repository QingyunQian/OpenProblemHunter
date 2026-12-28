# Exact critical portraits for prescribed common times

The [bidisk example](proof.md) has a stronger form. We give the details to distinguish large intersection **counts** from either multiplicities or imprecise periods.

**Theorem.** Fix $`k\ge2`$ and a finite or countably infinite nonempty list of schedules

```math
0\le m_a(n)<n,\qquad m_a(n)\ge1\ \text{for infinitely many }n.
```

Give each schedule any sequence of finite positive numbers $`b_a(n)`$. There is one holomorphic $`k`$-parameter family of degree $`d`$ polynomials with $`k`$ marked critical points and a single interior parameter $`o`$ with these properties.

* For **every** pair $`0\le m<n`$ all the individual critical-relation equations are proper divisor equations, with nonempty zero-dimensional simultaneous intersection.
* For each schedule there is a subsequence with $`n\to\infty`$ and balls about $`o`$ shrinking to $`o`$ on which the number of distinct simultaneous solutions described below, divided by

```math
b_a(n)(d^n+1)^k,
```

tends to infinity. All the counted solutions are transverse. Each marked point has **exact** preperiod $`m_a(n)`$ and **exact** eventual period $`n-m_a(n)`$. The eventual cycles are repelling and pairwise disjoint.

One can take $`d=9`$ for $`k=2`$ and $`d=5k+1`$ for $`k\ge3`$. In particular a fixed compactly supported nonnegative test function equal to one near $`o`$ detects the excess for all the schedules. Examples include constant positive earlier times and fixed positive eventual periods. The construction uses holomorphic parameter slices. We make no assertion for schedules eventually having $`m=0`$ or for equidistribution on full algebraic moduli spaces.

## 1. A common infinite word

Use the letters $`A=1`$, $`B=1/2`$ and start $`\alpha`$ with the single letter $`A`$. Visit every schedule infinitely often, for instance by successive initial segments. At the $`j`$th visit, to schedule $`a`$, suppose the word $`\alpha`$ has already been fixed through position $`h`$. Take a new $`n=n_j>5(h+2)`$ larger than the preceding times with $`m=m_a(n)>0`$. Set

```math
r=m-1,\qquad p=n-m,\qquad r+p=n-1.
```

Choose a word $`\beta_j`$ agreeing with the fixed prefix and having least preperiod $`r`$ and least eventual period $`p`$.

Here is an explicit choice, with positions starting at one.

* If $`r>h`$, extend the prefix to length $`r`$ ending in $`B`$. Use periodic block $`A`$ for $`p=1`$ and $`BA^{p-1}`$ otherwise.
* If $`r\le h`$, choose $`C`$ distinct from the letter in position $`r`$ when $`r>0`$, and choose $`C=A`$ when $`r=0`$. The period block starts with the already assigned positions $`r+1,\ldots,h`$. Append the letter other than $`C`$, then fill the rest of the block of length $`p`$ with $`C`$. There is a unique longest cyclic run of $`C`$, since the final run alone has length $`p-(h-r)-1>h-r`$. This proves primitivity.

In both cases the block is primitive and when $`r>0`$ its last letter differs from the letter at position $`r`$. The latter prevents a periodic tail from beginning any earlier, since every eventual period is a multiple of $`p`$.

Extend $`\alpha`$ using $`\beta_j`$ through a position $`L_j`$ chosen so large that

```math
L_j\ge j^3(1+b_a(n_j))(d^{n_j}+1)^k,
\tag{1}
```

and prescribe the opposite letter at $`L_j+1`$. This completes the step. The resulting $`\alpha`$ cannot be eventually periodic. Otherwise, with fixed eventual period $`p_*`$, for large $`j`$ the two words agree for at least $`p_*p`$ consecutive positions past the start of both periodic tails. This forces agreement forever, contradicting the prescribed mismatch.

## 2. Independent critical values and cyclic symmetry

Let $`\omega=e^{2\pi i/k}`$, $`c_i=2\omega^i`$ for $`0\le i<k`$, and

```math
I=\{0,\ldots,k-1\}\setminus\{1\},\qquad
b=\begin{cases}1&k=2,\\ k+1&k\ge3.\end{cases}
```

For small $`s=(s_q)_{q\in I}\in\mathbb C^{k-1}`$ put

```math
P_s(z)=(z^k-2^k)^2(z^k-1)(z^k-2^{-k})
\left(z^b+\sum_{q\in I}s_q z^q\right),\qquad
f(z)=M P_s(z)+Q_u(z).
```

Here $`Q_u`$ has degree at most $`2k-1`$, $`Q_u(c_i)=u_i`$, $`Q'_u(c_i)=0`$ by Hermite interpolation. The degree of $`f`$ is the stated $`d=4k+b`$, the leading coefficient $`M`$ is fixed, and the $`c_i`$ are simple critical points for large $`M`$ on the bounded parameter ranges below. Infinity is the only exceptional point. At $`s=0`$ the condition $`u_i=\omega^iu_0`$ implies $`f(\omega z)=\omega f(z)`$ by uniqueness of interpolation.

The simple roots $`\omega^i A,\omega^i B`$ of $`P_s`$ give disjoint inverse branches of $`f`$ on $`|w|<3`$ with images in $`|z|<2`$. All constants below can depend on $`k`$. Work first with $`|u_i|<6`$ and $`\|s\|`$ sufficiently small. Exactly as in Section 1 of the main proof the branches at $`z_*`$ have divided differences on $`|w|\le2`$ equal to

```math
\frac{1+O(M^{-1})}{M P_s'(z_*)}.
\tag{2}
```

For a binary word $`\sigma`$ let $`X_i(\sigma)`$ be its coded point using the branches at the letters multiplied by $`\omega^i`$. These holomorphic motions are injective in the word and the alphabets for different indices are disjoint. Application of $`f`$ is the shift. Each coded orbit is expanding since the inverse derivatives are bounded by $`C/M<1`$.

Use the ambient coordinates

```math
t_i=u_i-X_i(\alpha),\qquad s.
```

The simultaneous inverse equations are contractions on the closed radius-four polydisk in $`u`$ for $`|t_i|<2`$, since $`X_i`$ differs from its first rotated letter by $`O(1/M)`$ with $`u`$-derivatives of that same order by Cauchy estimates. Thus we have a holomorphic coordinate branch. Take the slice

```math
t_0=t,\qquad t_i=\gamma_i(s)t,\quad
\gamma_i(s)=\omega^i+\xi_i\cdot s,\qquad 1\le i<k.
\tag{3}
```

The complex rows $`\xi_i`$ have norm less than one and the dots are bilinear. On $`|t|<3/2`$, $`\|s\|<\epsilon`$ for a sufficiently small fixed $`\epsilon`$ the $`\gamma_i`$ stay away from zero and all the coordinates are in range. The parameter $`o`$ is $`(0,0)`$. At $`s=0`$ uniqueness of the contraction solution and cyclic symmetry give $`u_i=\omega^i u_0`$ and $`X_i(\sigma)=\omega^i X_0(\sigma)`$. The polynomial family varies in moduli. Its parameters are recovered from the polynomial by the critical values and the coefficients of $`P_s`$. An affine conjugacy from a member to a fixed polynomial has only finitely many possibilities by the images of two distinct fixed critical marks, and every conjugacy preserves the unique exceptional point.

## 3. Properness for all pairs of times

At $`t=0`$ none of the relations holds, since the coded word is not eventually periodic and the marks are outside the coding disks. At $`s=0`$ and $`u_i=c_i`$ all the relations hold at once. This parameter is on (3) since the initial letter $`A`$ gives $`t=2-X_0(\alpha)=1+O(1/M)`$. This proves properness and nonemptiness for individual divisors.

Fix $`0\le m<n`$. In ambient variables $`(u,s)`$ and at fixed $`s`$ the leading homogeneous parts in $`u`$ of the $`k`$ equations $`f^n(c_i)-f^m(c_i)=0`$ are nonzero constants times $`u_i^{d^{n-1}}`$. Indeed, starting at $`u_i`$, substitution in $`Q_u`$ has degree at most $`1+(2k-1)D<dD`$ when the current degree is $`D\ge1`$. The top forms have no common zero at infinity. The common affine fiber is finite, since a positive-dimensional projective closure would meet infinity. The ambient zero set in the coordinate domain thus has dimension at most $`k-1`$.

To choose all the slopes at once let $`N=(k-1)^2`$. Over the part of this zero set with $`s\ne0`$ and $`t_0\ne0`$, (3) imposes $`k-1`$ independent affine constraints in the $`N`$ entries of the slopes, one per row. The incidence set has dimension at most $`N`$, as is also seen by solving for one entry in each row where $`s_q\ne0`$. Decompose this analytic set into countably many smooth pieces by successive regular loci and singular loci. By Sard's theorem applied to the projection on each piece, for almost every slope array its fiber on every piece is discrete or empty. The fiber is then at most countable. The omitted part over $`s=0`$ is finite and the slice contains no solution with $`t_0=0`$. Thus the simultaneous analytic zero set on the slice cannot contain a positive-dimensional germ. There are countably many pairs of times. Fix one slope array outside their combined null set.

## 4. Counting by the joint logarithm

At visit $`j`$ set $`\Delta_i=X_i(\beta_j)-X_i(\alpha)`$ on the slice. They are nonzero and bounded by $`C(C/M)^{L_j}`$ on the entire domain. It suffices to solve

```math
t=\Delta_0,\qquad \gamma_i t=\Delta_i\quad(1\le i<k).
\tag{4}
```

The first equation gives a simple holomorphic graph $`t=T_j(s)`$ of the same small size, by Rouché on $`|t|=1/2`$ for large $`j`$. On that graph put

```math
H_{j,i}(s)=\log\frac{\Delta_i}{\gamma_i\Delta_0},\qquad H_{j,i}(0)=0.
```

The logarithms exist on the ball by nonvanishing and cyclic symmetry at zero. Write $`H_j`$ for the vector of these $`k-1`$ logarithms.

Let $`a_\ell`$ denote the letters of the common prefix of length $`L_j`$. For a rotated letter $`\omega^i a`$, the derivative of $`P_s`$ there is the derivative at $`s=0`$ times

```math
1+\sum_{q\in I}s_q\omega^{i(q-1)}a^{q-b}.
```

The derivative at $`s=0`$ is the same for all rotations of $`a`$. Expanding by the $`L_j`$ divided differences (2) and using the mismatch at the next letter gives

```math
H_{j,i}(s)=\sum_{\ell=1}^{L_j}
\left[
\log\left(1+\sum_{q\in I}s_q a_\ell^{q-b}\right)
-\log\left(1+\sum_{q\in I}s_q\omega^{i(q-1)}a_\ell^{q-b}\right)
\right]+E_{j,i}(s),
\qquad
\|E_{j,i}\|_\infty\le C(1+L_j/M).
\tag{5}
```

Indeed each relative divided-difference correction has a small logarithm of size $`O(1/M)`$ on a fixed ball. The final two differences are the same signed $`1/2`$ multiplied by the respective rotations, up to $`O(1/M)`$. Their ratio divided by $`\gamma_i`$ has a bounded logarithm there. Normalize the sum at zero. These bounds apply after substitution of the graph $`T_j`$, uniformly in $`j`$ and large $`M`$. Shrink $`\epsilon`$ at the outset in terms of $`k`$ so the displayed logarithms use the branches near one.

The derivative of the main sum at zero is

```math
\left(1-\omega^{i(q-1)}\right)_{1\le i<k,\,q\in I}
\operatorname{diag}_{q\in I}\left(\sum_{\ell=1}^{L_j}a_\ell^{q-b}\right).
```

The first matrix is invertible. A linear combination of the nonconstant characters of the cyclic group taking the same value at all its elements must vanish by Fourier orthogonality. More explicitly, writing $`a,b'`$ for the nonzero residues $`q-1`$ modulo $`k`$ gives

```math
-\sum_{i=1}^{k-1}\omega^{-ia}(1-\omega^{ib'})=k\,\mathbf 1_{a=b'}.
```

Each diagonal entry is between $`L_j`$ and $`C_k L_j`$. By the Cauchy bounds on (5) we can fix $`M`$ large enough so that for all large $`j`$

```math
\|DH_j(0)^{-1}\|\le C_2/L_j,\qquad
\sup_{\|s\|<\epsilon/2}\|D^2H_j(s)\|\le C_3 L_j.
\tag{6}
```

The order of choices is legitimate because all the error constants and the slope bound are uniform. Choose $`M`$ before selecting the generic slopes.

For $`\rho_j=1/j`$ and all sufficiently large $`j`$, every target $`y`$ of norm at most $`\rho_jL_j/(2C_2)`$ has a preimage in the closed $`\rho_j`$-ball where the derivative is invertible. Indeed apply the contraction principle to

```math
s\longmapsto s+DH_j(0)^{-1}(y-H_j(s)).
```

Its value at zero has norm at most $`\rho_j/2`$, and its derivative is bounded by $`C_2 C_3\rho_j<1/2`$ throughout the ball. Take the targets in $`(2\pi i\mathbb Z)^{k-1}`$. This gives at least $`c(L_j/j)^{k-1}`$ distinct solutions of (4), all at distance at most $`2/j`$ from $`o`$. The zeros are simple because the first equation in (4) is simple in $`t`$ and, on its graph, the others are the components of $`\exp H_j-1`$ multiplied by nonzero factors.

## 5. The actual relations are transverse

At a counted solution, $`u_i=X_i(\beta_j)`$, so the critical **value** has exact preperiod $`r`$ and exact eventual period $`p`$ by injectivity of the coding. The critical point, outside all coding disks, has preperiod $`r+1=m`$. Expansion and disjoint alphabets give repelling cycles that are disjoint for different $`i`$.

To check the defining equations including multiplicity, allow the starting point $`z`$ to be an independent variable, keeping the map fixed for differentiation in $`z`$. The derivative of

```math
f^{r+p}(z)-f^r(z)
```

at $`z=X_i(\beta_j)`$ is

```math
(f^r)'(z)\left((f^p)'(f^r z)-1\right)\ne0.
```

The coded point is a holomorphic root throughout the parameter domain. Thus by local division the actual relation evaluated at $`u_i`$ is a holomorphic unit times $`u_i-X_i(\beta_j)`$ near each counted solution. These are exactly the equations in (4). This proves multiplicity one and transverse landing. In particular these parameters lie in the support of the activity product, by the Buff–Epstein implication recalled in [Dujardin, Introduction](https://www.numdam.org/item/AFST_2013_6_22_3_445_0.pdf).

Finally $`c(L_j/j)^{k-1}/(b_a(n_j)(d^{n_j}+1)^k)`$ tends to infinity by (1), even in the smallest case $`k=2`$. Restrict to the visits to each given schedule. This proves the theorem.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
