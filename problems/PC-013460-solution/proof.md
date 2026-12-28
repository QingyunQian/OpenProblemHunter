# Vanishing of the self-intersection by a transverse mass cutoff

**Theorem.** On a compact complex surface, a closed positive current $`T`$ locally given by a diffuse transverse measure on disjoint holomorphic plaques has

```math
[T]\cdot[T]=0.
```

Consequently on $`\mathbb P^2`$ the answer to the question is **no**.

The intersection here is in cohomology. We will never have to multiply two singular currents. The issue with a fixed metric cutoff for the logarithmic potential is that nearby plaques can move with large relative speed. Instead we choose the cutoff to discard a prescribed amount of transverse mass. The resulting leafwise Laplacian is a variance. It depends only on **differences** of logarithmic velocities, for which three disjoint graphs give a uniform estimate.

The [second proof](forms.md) constructs smooth almost positive representatives for compact hypersurface laminations in all dimensions. It gives a uniform estimate along the plaques and vanishing pairings with other directed currents.

## 1. Local data

Normalize $`dd^c`$ by $`dd^c\log|w|=[0]`$ in one complex variable. Use a finite cover near the support by smaller flow boxes with room in larger ones. In a larger box write the plaques as graphs

```math
w=f_a(z),\qquad T=\int [w=f_a(z)]\,d\mu(a).
```

Use a finite transverse measure, supported on the parameter set, with no atoms. Indeed any atom charges a local analytic disk. As usual one may keep a compact family of plaques covering the smaller box, by cutting down the transversal in the larger box. Graphs are bounded there and continuous in the parameter in the compact-open topology. We use only disjointness, holomorphicity and invariance of the measure under identification of transversals. No transverse derivatives are assumed.

A local potential is

```math
U(z,w)=\int\log|w-f_b(z)|\,d\mu(b).
\tag{1}
```

It is locally integrable by integrating first in $`w`$, and $`dd^cU=T`$ by the divisor formula. It can be $`-\infty`$ on the lamination.

We recall two elementary facts about the charts.

* On compact subdisks, for $`a\ne b`$ put $`l_b(z)=\log|f_a(z)-f_b(z)|`$, with $`a`$ understood. Then $`l_b`$ is harmonic. Its first and second derivatives are bounded by $`C(1+|l_b|)`$ by applying the interior estimates and Harnack inequality to $`C_0-l_b>0`$, with $`C_0`$ fixed.
* Overlaps can be shrunk about a support point so that nearby plaques in the two charts are identified and carry the same measure. This is the flow-box property of a measured lamination. Even if one starts with separate graph representations of the same current, their tangent lines agree everywhere on the support. Indeed the trace-normalized integration direction is determined almost everywhere by the current and is continuous there in either chart. To see local uniqueness, write a plaque of the second family as a graph $`g`$ over the first coordinate, tangent to the first family at each of its points. If it meets $`f_a`$ and is distinct, put $`h=g-f_a`$. At each nearby point where $`h\ne0`$, the plaque through $`(z,g(z))`$ has derivative $`g'(z)`$. The first estimate, applied at $`z`$ to that plaque and $`f_a`$, gives

```math
|h'(z)/h(z)|\le C(1+|\log|h(z)||).
```

This is impossible near an isolated zero of finite order. Hence the plaques agree locally. Their transverse measures then agree by testing the current on the common graph family, for example using a product of a function of the plaque label with a smooth horizontal area form of integral one. Continuous tests suffice since these are order-zero currents.

## 2. Three moving points

There is a constant depending only on the interior disk such that for $`a,b,d`$ pairwise distinct,

```math
|\nabla l_b-\nabla l_d|\le C(1+|l_b-l_d|).
\tag{2}
```

In fact the holomorphic function

```math
h=\frac{f_a-f_b}{f_a-f_d}
```

omits $`0,1,\infty`$. By Montel's theorem this family is normal in the spherical metric. When $`1/2\le|h(z)|\le2`$, the spherical derivatives on compact subsets are uniformly bounded, giving the asserted bound for $`\nabla\log|h|`$ there. When $`|h(z)|\le1/2`$, equicontinuity gives a disk of uniform radius about $`z`$ on which $`|h|<3/4`$. Apply the interior gradient estimate to the positive harmonic function $`-\log|h|`$ on that disk. For $`|h(z)|\ge2`$ use $`1/h`$. This proves (2), which is also immediate when $`b=d`$. The omission of 1 is essential.

## 3. Trimming by mass and the variance identity

Fix $`0<t<\mu(\text{transversal})`$ and, on the plaque $`a`$, define

```math
V_t(z,f_a(z))=
\min_{c\in\mathbb R}
\left\{\int\log(e^{l_b(z)}+e^c)\,d\mu(b)-tc\right\}.
\tag{3}
```

For $`b=a`$ read $`e^{l_b}=0`$. The unique minimizer solves

```math
\int p_b\,d\mu(b)=t,\quad
p_b=\frac{e^c}{e^{l_b}+e^c}.
\tag{4}
```

Indeed the left side increases continuously and strictly from 0 to the total mass, by diffuseness. For fixed $`t`$ the minimizing $`c`$ is continuous on the support in a compact subbox, as follows by bracketing the root and continuity of the integral. Moreover $`c\to-\infty`$ uniformly there as $`t\downarrow0`$, since the graph distances are bounded above and hence (4) bounds $`t`$ from below at each fixed $`c`$.

These are finite functions, twice differentiable along each plaque. To justify differentiation inside the integrals, take $`c`$ in any bounded interval. For $`b\ne a`$ all derivatives in $`z`$ of the integrand through order two are bounded by a constant times

```math
(1-p_b)(1+|l_b|^2)
```

using Section 1. This stays bounded even as $`l_b\to-\infty`$. The mixed derivatives with $`c`$ have the same control and the pure $`c`$ derivatives are bounded. The second derivative of the objective in $`c`$ is $`R=\int r_b\,d\mu(b)>0`$, where $`r_b=p_b(1-p_b)`$. The implicit function theorem applies, and on each compact subbox the leafwise derivatives needed below are bounded for fixed $`t`$ (the continuous positive $`R`$ has a positive minimum there).

Use the ordinary real Laplacian of the leaf coordinate. Differentiating (4) gives

```math
\nabla c=\frac{\int r_b\nabla l_b\,d\mu(b)}R.
```

In the first derivative of (3) the terms involving $`\nabla c`$ cancel. Using $`\Delta l_b=0`$ in the second gives

```math
\begin{aligned}
\Delta V_t
&=\int r_b|\nabla l_b|^2\,d\mu(b)
-\frac{|\int r_b\nabla l_b\,d\mu(b)|^2}{R}\\
&=\frac1{2R}\iint r_b r_d|\nabla l_b-\nabla l_d|^2\,d\mu(b)d\mu(d).
\end{aligned}
\tag{5}
```

In particular (2) and $`|l_b-l_d|\le |l_b-c|+|l_d-c|`$ show that

```math
0\le\Delta V_t
\le C\int r_b(1+|l_b-c|^2)\,d\mu(b)
\le C'\sqrt{t}.
\tag{6}
```

For the last inequality use $`l_b-c=\log((1-p_b)/p_b)`$ and the boundedness of

```math
p^{1/2}(1-p)\big(1+|\log((1-p)/p)|^2\big)
```

on $`(0,1)`$, followed by Cauchy–Schwarz and (4). There is no lower bound on $`R`$ needed as $`t\to0`$ and no energy assumption on $`\mu`$.

## 4. Compatibility on overlaps, including infinite potentials

Index the boxes by $`i`$. Work also with boxes disjoint from the support, using zero local potentials there. Let $`H_{ij}`$ denote the **smooth pluriharmonic representative** of the distribution $`U_i-U_j`$ on an overlap. Such a representative exists by $`dd^c(U_i-U_j)=0`$ and local elliptic regularity. We claim that on compact parts of the overlap in the support,

```math
V_{i,t}-V_{j,t}=H_{ij}+o(1)
\tag{7}
```

uniformly. This is a comparison of finite quantities, even where neither original potential is finite.

To prove (7), shrink about an overlap point. Use a common subfamily of nearby plaques of positive transverse mass $`m`$, with measure $`\nu`$ in the common labeling. The remaining plaques in either potential are a positive distance away in their respective defining coordinates. More explicitly, one can take a relatively compact open neighborhood of the central plaque label inside a common flow box and then shrink the spatial neighborhood once more. Compactness and the graph coordinates separate the complementary labels from the new neighborhood. The defining functions $`g_{i,b}=w_i-f_{i,b}(z_i)`$ and $`g_{j,b}`$ for each matched plaque have the same simple zero hypersurface here. Their ratio extends to a holomorphic unit, with its modulus and reciprocal uniformly bounded. Indeed one can divide in the first graph coordinate by integrating the vertical derivative of the second defining function from the graph to the point. Transversality at the central plaque and continuity of the graphs and their derivatives give the bounds after shrinking the neighborhoods. Thus

```math
D_b=\log|g_{i,b}/g_{j,b}|
```

is uniformly bounded and defined across the plaque. The integral of $`D_b`$ over the matched family, plus the difference of the ordinary far-plaque potentials, is exactly $`H_{ij}`$. This follows first in distributions by (1), and then pointwise since these terms are continuous, in fact pluriharmonic.

We may replace each trimmed potential by the sum of its **untrimmed** far part and its near part minimized as in (3) with the same $`t<m`$. The error is nonnegative in the original minus the replacement and is bounded by evaluating the original at the near minimizer. It tends uniformly to zero, since that minimizer tends uniformly to $`-\infty`$ and on the far part

```math
0\le\log(|g|+e^c)-\log|g|\le e^c/|g|.
```


For the two near minima interpolate the logarithms by $`l_{j,b}+sD_b`$, $`0\le s\le1`$. The single plaque through the test point has zero mass. The derivative of the minimum with respect to $`s`$ is

```math
\int(1-p_{s,b})D_b\,d\nu(b).
```

This follows by the same minimization equation, with $`\int p_{s,b}\,d\nu=t`$. Its difference from $`\int D_b\,d\nu`$ is bounded by $`t\sup_b|D_b|`$. Integration in $`s`$ proves (7) locally, and a finite subcover gives the compact version. This is where choosing the same **mass**, without normalizing it by the individual chart mass, is used.

## 5. Pairing with a smooth representative

Take a smooth partition of unity $`\chi_i`$ compactly subordinate to the boxes on the surface. Put

```math
\psi_i=\sum_j\chi_j H_{ij}.
```

The cocycle identity gives $`\psi_i-\psi_j=H_{ij}`$. Hence the $`dd^c\psi_i`$ define one global smooth closed form $`\Theta`$ representing $`[T]`$, since the distributions $`U_i-\psi_i`$ glue and their $`dd^c`$ is $`T-\Theta`$.

Write $`B_{i,t}=V_{i,t}-\psi_i`$ on the support in the charts that meet it. Take $`t`$ smaller than all the positive chart masses. By (6),

```math
\lim_{t\downarrow0}\sum_i\int\chi_i\,dd^c_{\rm leaf} B_{i,t}\,d\mu_i
=-\int T\wedge\Theta.
\tag{8}
```

Here each term on the left means integration of the leafwise form on each graph followed by transverse integration. For fixed $`t`$, integration by parts on each graph, with compactly supported test function $`\chi_i`$, rewrites the sum as

```math
\sum_i\int B_{i,t}\,dd^c\chi_i\wedge T
=\sum_{i,j}\int\chi_j(B_{i,t}-B_{j,t})\,dd^c\chi_i\wedge T.
```

The equality uses $`\sum_i dd^c\chi_i=0`$. Every difference on the right tends uniformly to zero on the relevant compact overlap by (7). The remaining measures are fixed and finite, so the sum tends to zero. No derivatives of the transition errors are required. Equation (8) proves the theorem.

Finally in $`\mathbb P^2`$ normalize the Fubini–Study form by $`\int\omega^2=1`$. Then $`[T]=(\int T\wedge\omega)[\omega]`$. Its square is strictly positive for a nonzero positive current, contrary to the theorem.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
