# Connectedness in the full marked parameter space

**Answer.** Yes for every $`d\ge3`$. The argument keeps the coordinate $`a`$, not just the constant term $`a^d`$.

We use tori with **unequal** escape rates. The energy estimate for a radial lift controls a simultaneous angular translation whose speeds can then be chosen rationally independent. A comparison between different orders of the escape rates is needed because a lifted torus can have more than one component.

The [extension](covers.md) proves connectedness after further finite marking with restricted branching, a winding result in arbitrarily small neighborhoods, and common angular limits with quantitative estimates up to tied heights.

## 1. Critical-value coordinates and their covering

Write $`D=d-1`$, $`p=(c_1,\ldots,c_{d-2},a)`$, $`P=P_p`$, $`G=\max_j g_j`$ and $`H_j=d g_j=g_P(P(c_j))`$, where $`g_P`$ denotes the dynamical Green function. Use the following open convex cone of vectors indexed by the $`D`$ critical labels:

```math
C=\{x\in\mathbb R^D:\min_j x_j>0,\ \max_j x_j<d\min_j x_j\}.
```

Set $`X=H^{-1}(C)`$ and $`Y=\{w:\log |w|\in C\}`$, with logarithms taken coordinatewise. On $`X`$ we have a holomorphic map

```math
F:X\longrightarrow Y,\qquad F_j(p)=\phi_P(P(c_j)),\qquad
 \log|F_j|=H_j .
```

Indeed all critical values are strictly above $`G`$, where the Böttcher coordinate $`\phi_P`$ is univalent. Normalize it with leading coefficient $`d^{-1/(d-1)}`$, the positive root for the polynomial in the question. The normalization and holomorphicity at infinity extend holomorphically to this domain by the functional equation and continuation from higher levels. We use the usual polynomial escape-rate facts as in [Dujardin–Favre, Section 6](https://arxiv.org/pdf/math/0601612). In particular $`g_j`$ are continuous plurisubharmonic and pluriharmonic on their positive loci.

Properness of $`G`$ can also be seen directly. The homogeneous degree-$`d`$ critical values $`P(c_j)`$ have no common zero on the parameter unit sphere. Indeed if all critical points map to zero, each distinct critical point contributes at least its critical multiplicity plus one to the fiber, forcing only one distinct critical point, necessarily 0, and $`a=0`$. Thus for large parameter norm $`R`$ at least one critical value has modulus $`\ge c R^d`$. At $`|z|\ge C_d R`$ the leading monomial dominates and $`g_P(z)=\log|z|+O_d(1)`$ there by iteration. This proves properness, which also proves $`F`$ proper relative to $`Y`$ by the log-modulus identity. Its fibers are finite, as compact analytic subsets of affine space. It is onto by the proper finite mapping theorem, since $`Y`$ is connected and $`X`$ nonempty (take a large unicritical parameter).

Let $`Y^*`$ be obtained by deleting all complex diagonals $`w_i=w_j`$, $`i\ne j`$, and $`X^*=F^{-1}(Y^*)`$. We claim

```math
F:X^*\longrightarrow Y^*\quad\text{is a connected finite unbranched cover}. \tag{1}
```


**Connectedness.** Each component of $`X`$ maps properly and openly onto $`Y`$. Hence each meets the preimage of the full diagonal. By univalence all the critical values on this preimage coincide, and the fiber multiplicity count just used implies that every critical point is 0. Conversely every escaping parameter with $`c_1=\cdots=c_{d-2}=0`$ belongs to this preimage. It is connected in the $`a`$-plane. The positive escape-rate locus there contains the exterior of a disk by properness and has no bounded component by the maximum principle, since the rate is continuous, harmonic where positive and zero on the boundary. Thus $`X`$ is connected. Removing the proper complex analytic subset of collisions leaves it connected.

**Local inverses.** We give details to avoid any implicit assumption about ramification when two heights are equal. At $`p\in X^*`$ the critical points are simple and $`a\ne0`$. Use disjoint small disks about them, below a level $`b`$ strictly between $`G`$ and $`\min H_j`$, whose images are above $`b`$. In each disk add $`s_j\chi_j(z)`$ to $`P`$, where $`\chi_j`$ is smooth supported in the disk and identically 1 near its center. For small complex $`s_j`$ the result $`P_s`$ is quasiregular, with the same branch points, and the images of all these disks remain above $`b`$ in the original Green function. Their orbits thereafter use $`P`$ and never return.

Straighten as follows. On the disks use the complex dilatation of $`P_s`$, pull it back by the original $`P`$ to all first entries, and use zero elsewhere. This structure is invariant for $`P_s`$, has norm uniformly less than 1 and depends holomorphically on $`s`$ in $`L^\infty`$. In fact the first-entry sets are fixed, and on the disks the coefficient is the ratio of the antiholomorphic and holomorphic derivatives, set to zero on the holomorphic neighborhoods of the criticals. The normalized integrating map $`h_s`$ is conformal above $`b`$. Normalize at infinity to have derivative 1 and by $`h_s(0)=0`$. By the measurable Riemann mapping theorem with holomorphic dependence,

```math
\widetilde P_s=h_s P_s h_s^{-1}
```

is a holomorphic family of polynomials with leading coefficient $`1/d`$ and marked criticals $`h_s(c_j)`$, including 0. For holomorphicity one can interpolate the polynomial using $`d+1`$ points outside the disks, whose images under $`P_s`$ are independent of $`s`$. Choose the local $`d`$th root of its constant term continuing $`a`$. The resulting parameters $`p_s`$ stay in $`X^*`$.

By the normalizations $`\phi_{\widetilde P_s}\circ h_s=\phi_P`$ near infinity. The equality continues above $`b`$ for small $`s`$. For example, the Green function of $`\widetilde P_s`$ at $`h_s(z)`$ equals $`g_P(z)`$ there by iteration, and $`G(p_s)<b`$ by continuity. Hence

```math
F_j(p_s)=\phi_P(P(c_j)+s_j).
```

The right side coordinates are independently nonsingular by univalence. This proves the local inverse assertion and (1).

## 2. The measures on the tori

Fix a strict ordering of the $`D`$ real coordinates of $`C`$, and let $`C_o`$ be this open chamber. The cover over it identifies, using polar coordinates, with $`C_o\times M_o`$, with $`M_o`$ a finite covering of $`\mathbb T^D=\mathbb R^D/(2\pi\mathbb Z)^D`$. Indeed the chamber is contractible and all angles are allowed there. Let $`dm`$ be lifted Lebesgue angular measure with the same normalization on every sheet. For $`v\in C_o`$ write

```math
p_v(t,\theta)=F^{-1}(\exp(tv+i\theta)),\qquad t>0,\quad\theta\in M_o,
```

using the indicated lift. The notation retains all sheets. These parameters are uniformly bounded for $`0<t\le1`$ for fixed $`v`$, by properness of $`G`$.

Use $`dd^c`$ normalized so that $`dd^c\log|z|=\delta_0`$ in the plane. Then for normalized angular measure

```math
(p_v(t,\cdot))_*dm
   =\bigwedge_j dd^c\max(H_j,tv_j)
   \longrightarrow \bigwedge_j dd^c H_j =d^D\bigwedge_j dd^c g_j . \tag{2}
```

The support of each factor is in $`\{H_j=tv_j\}`$ by pluriharmonicity above zero. The intersection is in $`X^*`$ and in local log coordinates $`z_j=\log F_j`$ the product is exactly the product of the normalized angular measures at the specified real parts. The convergence is Bedford–Taylor continuity for locally uniform limits of continuous plurisubharmonic functions, with common compact support of the products. In particular the limiting support is exactly the $`S`$ in the question.

## 3. A finite radial energy

For each such $`v`$ the lift satisfies

```math
\int_0^1\int_{M_o}|\partial_t p_v(t,\theta)|^2\,dm(\theta)\,dt<\infty . \tag{3}
```

To prove this, on the full affine parameter space form the positive current

```math
T_v=\left(dd^c \max_j (H_j/v_j)\right)^{D-1}.
```

It has finite trace on compact sets by the continuity of its plurisubharmonic potential. Near the lifted tori choose coordinates $`z_j=\log F_j`$ and, using the final label as reference, set

```math
\zeta=z_D/v_D,\qquad \eta_j=z_j/v_j-\zeta\quad (j<D)
```

with the labels numbered $`1,\ldots,D`$ here. The potential is $`\Re\zeta+\max(0,\Re\eta_1,\ldots,\Re\eta_{D-1})`$. Thus $`T_v`$ is a fixed positive multiple of integration over the complex $`\zeta`$ lines at $`\Re\eta=0`$, averaged in $`\Im\eta`$. To check the formula, smooth the maximum by

```math
m_b(x)=b^{-1}\log(1+\sum_j e^{b x_j}).
```

It converges uniformly to the maximum and its gradient maps $`\mathbb R^{D-1}`$ diffeomorphically onto the interior of the standard simplex. Its real Hessian determinant times Lebesgue measure therefore has constant positive total mass and concentrates at zero by scaling. In the complex top power in $`\eta`$, the density is a fixed positive multiple of this determinant times Lebesgue measure in the imaginary coordinates, proving the assertion.

Wedge with the Euclidean Kähler form in parameter space. On a $`\zeta`$ line its density is a constant times the squared norm of the complex derivative of the inverse chart in $`\zeta`$. This equals $`|\partial_t p_v|^2`$ since $`\Re\zeta=t`$ and fixing $`\Im\zeta,\Im\eta`$ fixes the angles. The change from these imaginary coordinates to angles has constant nonzero Jacobian. Hence integrating the trace over the lifted region between any two positive radial levels gives exactly the corresponding integral in (3) up to a fixed factor. The local calculation patches by change of coordinates or partition of unity, counting each lifted point once. All the regions up to level 1 are contained in one compact set. Letting the lower level tend to zero proves (3).

## 4. A separation has constant label on each lifted torus component

Suppose $`S=S_0\sqcup S_1`$ with nonempty disjoint compact pieces, separated by a distance $`\rho>0`$. In each chamber choose one positive vector $`v`$ with coordinates linearly independent over $`\mathbb Q`$. For a connected component $`M`$ of $`M_o`$ let $`p(t)=p_v(t,\cdot)|_M`$. By (3) there is a limit $`p(0)`$ in $`L^2(M)`$, with

```math
\|p(t)-p(0)\|_2^2\le t\int_0^t\|\partial_s p(s)\|_2^2\,ds=o(t).
```

By (2) the combined distribution of the limits is supported on $`S`$, so each limit lies in $`S`$ a.e. Denote its binary label by $`b(\theta)`$.

Write $`R_h`$ for lifted translation by $`hv`$. Holomorphicity in log coordinates gives

```math
\left.\partial_h\right|_{h=0}p(t,R_h\theta)=i\partial_t p(t,\theta).
```

For $`h>0`$ small choose $`t_h\in[h,2h]`$ with

```math
h\|\partial_t p(t_h)\|_2^2\le\int_h^{2h}\|\partial_t p(s)\|_2^2 ds=o(1).
```

By the angular derivative identity and translation invariance of measure,

```math
\|p(0)\circ R_h-p(0)\|_2
 \le 2\|p(t_h)-p(0)\|_2+h\|\partial_t p(t_h)\|_2=o(\sqrt h).
```

When the labels differ, the squared displacement is at least $`\rho^2`$. Consequently $`\|b\circ R_h-b\|_1=o(h)`$. Telescoping the translation by any fixed positive time into equal small steps shows exact invariance in $`L^1`$.

A connected finite torus cover is $`\mathbb R^D`$ modulo a finite-index sublattice of $`(2\pi\mathbb Z)^D`$. Its characters have rational frequency vectors, so none except the constant character is invariant under the full translation flow by $`v`$. Therefore $`b`$ is a.e. constant on $`M`$. Give the entire component of the cover over $`C_o`$ this constant label.

## 5. Gluing the labels

Take a small simply connected angle box $`B`$ in which all angular coordinates are pairwise distinct modulo $`2\pi`$. Over $`C\times B`$ there is no complex collision, even on real height walls. Choose any one inverse branch $`p(x,\theta)`$ there. It is holomorphic in $`x+i\theta`$. For the two chosen vectors $`v,v'`$ of any two chambers and any smooth test function $`\psi`$ compactly supported in $`B`$, we have

```math
\int_B \big(p(tv',\theta)-p(tv,\theta)\big)\psi(\theta)\,d\theta=O_\psi(t). \tag{4}
```

Indeed integrate along $`x=t((1-s)v+sv')`$, $`0\le s\le1`$. The derivative in $`s`$ is $`-it(v'-v)\cdot\partial_\theta p`$. Integrate by parts in angle. Properness of $`G`$ gives a uniform bound for $`p`$ along the segment for $`0<t\le1`$, proving (4).

The two $`L^2`$ limits restricted to this box on this branch are thus equal as distributions and a.e. Their component labels agree. This comparison requires no extension of a landing map through a collision and no pointwise landing theorem.

We now have a locally constant label throughout $`X^*`$. To spell out the extension, at any point of $`Y^*`$ take a small product box in height and angle with a chosen inverse branch and no complex collision. Take the height part convex. Each strict chamber meeting the box contributes a single label on this branch there. Choose an angle in the box with all coordinates distinct, and a smaller angle box about it. The branch continues over the full cone times this smaller angle box by (1) and simple connectivity. Formula (4) shows that all the chamber labels in the original box agree. Extend by this value. These extensions agree on overlaps by density of strict heights.

By (1) the resulting label is constant. In any one chamber (2) now assigns zero limiting mass to one of the two relatively open pieces of $`S`$. This contradicts the definition of support, and proves connectedness.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
