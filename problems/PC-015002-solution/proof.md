# A holomorphic surface with unbounded normalized intersection masses

The proposed convergence fails for general holomorphic families. We give a degree-nine polynomial example with $`k=2`$ and $`m(n)=1`$ for every $`n\ge2`$. All intersections are proper. Along a subsequence the normalized masses on one compact set tend to infinity, even counting just distinct points. The parameter surface is analytic and is not assumed algebraic.

The [extension](schedules.md) gives simple transverse intersections, exact preperiods and periods, and arbitrary growth rates for all numbers of marked points. A single holomorphic family handles a prescribed countable list of schedules having positive earlier time infinitely often.

## 1. Four inverse branches and two independent critical values

For a sufficiently large positive **fixed** number $`M`$ take

```math
P_s(z)=(z^2-4)^2(z^2-1)(z^2-1/4)(z+s),\qquad
f(z)=M P_s(z)+Q_{u,v}(z).
```

Here $`Q_{u,v}`$ is the unique polynomial of degree at most three with values $`u,v`$ at $`2,-2`$ respectively and derivative zero at both. Its coefficients are linear in $`u,v`$. We have marked critical points $`2,-2`$ with images $`u,v`$. For $`s=0,v=-u`$ the polynomial is odd.

Work initially with $`|u|,|v|<6`$ and $`|s|<1/8`$. For each $`a\in\{1,1/2,-1,-1/2\}`$ there is an inverse branch $`g_a`$ of $`f`$ over $`|w|<3`$ taking values near $`a`$. Uniformly there,

```math
g_a(w)=a+\frac{w-Q_{u,v}(a)}{M P_s'(a)}+O(M^{-2}).
```

Indeed solve $`P_s(z)+M^{-1}(Q_{u,v}(z)-w)=0`$ at the simple root $`a`$ by the holomorphic implicit function theorem, uniformly on compact parameter bounds with a little room in $`w`$. On $`|w|,|w'|\le2`$ the divided differences satisfy

```math
\frac{g_a(w)-g_a(w')}{w-w'}
=\frac{1+O(M^{-1})}{M P_s'(a)}
\tag{1}
```

by the derivative estimate on the remainder (also use the derivative if the arguments coincide). The four images lie in small disjoint disks in $`|z|<2`$ and the branches are contractions there.

For a one-sided infinite word $`\sigma`$ on these symbols put

```math
X(\sigma)=\lim_{r\to\infty}g_{\sigma_1}\circ\cdots\circ g_{\sigma_r}(0).
```

This is holomorphic in $`(u,v,s)`$ by uniform convergence. Applying $`f`$ deletes the first letter. Distinct words give distinct points by disjointness and injectivity. Also $`X(\sigma)=\sigma_1+O(M^{-1})`$ uniformly over all words. A minus sign on a word negates each letter.

Choose positive words on $`\{1,1/2\}`$ by

```math
W_1=1,\quad p_j=|W_j|,\quad W_{j+1}=W_j^{k_j}(1/2),\quad L_j=k_j p_j,
```

with positive integers $`k_j`$ large enough that $`L_j\ge j^2 9^{2(p_j+1)}`$. The nested words define an infinite word $`\alpha`$. Write $`\beta_j=W_j^\infty`$. The common prefix of $`\alpha`$ and $`\beta_j`$ has length exactly $`L_j`$, since the next symbols are $`1/2`$ and $`1`$. In particular $`\alpha`$ is not periodic. If it had period $`p`$, then for large $`j`$ its first $`p_j+p`$ letters agree with $`\beta_j`$, forcing $`p_j`$ to be a period of $`\alpha`$ by checking the shift on the first $`p`$ letters. That would give equality with $`\beta_j`$.

## 2. One fixed holomorphic parameter surface

Change the ambient parameters to

```math
t_+=u-X(\alpha),\qquad t_-=v-X(-\alpha),\qquad s\text{ unchanged}.
```

On $`|t_\pm|<2`$ and $`|s|<1/10`$ these are bona fide coordinates for the branch we use. Indeed the simultaneous fixed point equations $`u=t_++X(\alpha)`$ and $`v=t_-+X(-\alpha)`$ map the closed radius-four bidisk into itself, with derivatives in $`u,v`$ of size $`O(M^{-1})`$ by the uniform estimates and Cauchy's formula. They give a unique holomorphic inverse. All estimates below use these coordinates.

For a constant $`|\xi|<1`$ take the bidisk

```math
\Lambda=\{(t,s):|t|<3/2,\ |s|<1/12\},\qquad
t_+=t,\quad t_-=\gamma(s)t,\quad \gamma(s)=-1+\xi s.
\tag{2}
```

At $`s=0`$ this gives $`v=-u`$ by uniqueness and the symmetry $`f_{-v,-u,0}(z)=-f_{u,v,0}(-z)`$. Thus the slice is nontrivial even in moduli. The critical values vary there, and among this family at most finitely many maps can be conjugate to a fixed one. The unique exceptional point is infinity (there are distinct finite critical points), so such a conjugacy is affine and is determined by where it sends the two marked critical points in a fixed finite critical set.

Use $`m(1)=0`$ and $`m(n)=1`$ for $`n\ge2`$. Each relation is a proper divisor equation on (2). At $`t=0`$ neither holds, by the first-letter locations and the nonperiodicity above. They hold simultaneously at $`s=0,u=2,v=-2`$, which lies in (2) since then $`t=2-X(\alpha)=1+O(M^{-1})`$.

We can and do fix $`\xi`$ so that **all** intersections have dimension zero. To see this work first in the ambient three-parameter domain. For fixed $`s`$ and $`n\ge2`$ the leading homogeneous parts in $`(u,v)`$ of

```math
f^{n-1}(u)-u,\qquad f^{n-1}(v)-v
```

are nonzero constants times $`u^{9^{n-1}},v^{9^{n-1}}`$, respectively, by induction on the iterate (the Hermite term has degree at most three in its argument and one in the coefficients). Thus there is no common polynomial factor and the common zeros are finite at fixed $`s`$. The same holds at $`n=1`$. Hence in the ambient domain there are at most countably many irreducible curve components over all $`n`$, and none lies over $`s=0`$. A curve in two different slices would lie in $`\{s=0\}\cup\{t_+=t_-=0\}`$, impossible by fiber finiteness and nonperiodicity. Excluding at most countably many $`\xi`$ suffices, since an intersection containing a curve piece would force the containing irreducible curve to satisfy the slice equation by analytic continuation.

## 3. Counting distinct simultaneous relations

On this fixed surface set

```math
\Delta_{\pm,j}=X(\pm\beta_j)-X(\pm\alpha).
```

Both are nowhere zero and bounded by $`C(C/M)^{L_j}`$ because the first $`L_j`$ inverse branches agree. At time $`n_j=p_j+1`$ a sufficient condition for both return equations is

```math
t=\Delta_{+,j}(t,s),\qquad \gamma(s)t=\Delta_{-,j}(t,s).
\tag{3}
```

Indeed then the two critical values equal the two coded periodic points. For all large $`j`$, uniformly in $`|s|<1/12`$, the first equation has one simple root $`t=T_j(s)`$ in $`|t|<1/2`$ by Rouché's theorem, hence a holomorphic root with the same small bound as $`\Delta_{+,j}`$. On this graph let

```math
R_j(s)=\frac{\Delta_{-,j}(T_j(s),s)}
{\gamma(s)\Delta_{+,j}(T_j(s),s)}.
```

It is nonvanishing and $`R_j(0)=1`$ by oddness. Let $`H_j=\log R_j`$ with $`H_j(0)=0`$.

We show that the image of a fixed small $`s`$-disk under $`H_j`$ contains a disk of radius $`c L_j`$ about zero. This is the source of the large number of isolated intersections. Put $`a_i=\alpha_i`$ for $`1\le i\le L_j`$. Expanding each difference by (1) at the common initial letters gives a product of $`L_j`$ divided differences times the final difference at the first mismatch. Those final differences are $`1/2+O(M^{-1})`$ and $`-1/2+O(M^{-1})`$, respectively. Also

```math
\frac{P_s'(a_i)}{P_s'(-a_i)}
=\frac{1+s/a_i}{1-s/a_i},
```

since the factor preceding $`z+s`$ in $`P_s`$ is even. Consequently

```math
H_j(s)=\sum_{i=1}^{L_j}
\left(\log(1+s/a_i)-\log(1-s/a_i)\right)+E_j(s),\qquad
\sup_{|s|<1/12}|E_j(s)|\le C_4(1+L_j/M).
\tag{4}
```

For clarity, take the small logarithm of each correction $`1+O(M^{-1})`$ separately, before multiplying. The ratio of final differences divided by $`\gamma(s)`$ has a bounded logarithm near 1. Subtract each logarithm's value at zero when assembling the normalized expression. All estimates are uniform after substituting $`T_j(s)`$, with constants independent of the word lengths and of $`M`$ for sufficiently large $`M`$.

By Cauchy's estimate the derivative of the error at zero is $`O(1+L_j/M)`$, while the main derivative is $`\sum_i 2/a_i\ge 2L_j`$. Choose $`M`$ large once and for all. Then $`|H_j'(0)|\ge L_j`$ for all large $`j`$, and on $`|s|\le1/24`$ one has $`|H_j''|\le C_5 L_j`$ by (4). Fix a sufficiently small $`\rho\in(0,1/24)`$. On its boundary the deviation from $`H_j'(0)s`$ is at most $`\rho L_j/4`$. By Rouché, every value $`2\pi i h`$ with $`h\in\mathbb Z`$ and $`|2\pi h|<\rho L_j/2`$ is attained inside. These preimages are distinct and solve $`R_j=1`$, hence (3). There are at least $`c_1L_j`$ such points in $`|t|\le1/2`$, $`|s|\le\rho`$ for some $`c_1>0`$ independent of $`j`$.

## 4. Failure of convergence

Take one nonnegative smooth compactly supported test function on $`\Lambda`$ equal to one on that closed bidisk. Each isolated intersection contributes at least one. Here $`e=1`$ and the normalized mass against this test is at least

```math
\frac{c_1 L_j}{(9^{p_j+1}+1)^2}\ \longrightarrow\ +\infty .
```

The product of activity currents has locally finite mass by continuity of the local potentials. This disproves the proposed limit.

There is no conflict with the degrees of the return equations in the ambient affine polynomial parameters. The **same** two-dimensional holomorphic slice (2) is used for the entire sequence. Its defining equations involve infinite coded motions. The large mass comes from the winding of the ratio of two very small holomorphic displacements along that slice.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
