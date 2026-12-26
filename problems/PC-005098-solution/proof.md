# Five parameters suffice for a smooth ring family at any fixed coupling

I prove an upper bound on the dimension of a smooth family of pairwise inequivalent solutions, using the metric and the Maxwell **field strength** as in the question. The angular lattice is included. In particular I allow a continuous shear of its second generator, even though counting only the size of the surviving circle would give a simpler parameter count.

Use [Colling and Liu, (3.8)–(3.14)](https://arxiv.org/pdf/2606.26263), with $`\alpha=4`$. Write

```math
Q=|K|^2,\quad P=4y(1-y),\quad
 C=c+\frac{2\lambda}{\sqrt3}\chi^2,\qquad
 J=\beta+4c\chi+\frac{8\lambda}{3\sqrt3}\chi^3.
```

Here $`C,J`$ are scalar polynomials, with $`J_\chi=4C`$. In the adapted angular coordinates the horizon metric is

```math
\frac{\Gamma}{P}dy^2+Q(d\phi^1+\omega d\phi^2)^2+
 \frac{P}{\Gamma Q}(d\phi^2)^2,\qquad
 K=\partial_{\phi^1},\quad \omega'=-\frac{J}{\Gamma Q^2}.
 \tag{1}
```

A prime denotes $`d/dy`$. The magnetic part is recovered by (3.2) or (3.12) of that paper. The additive constant of $`\omega`$ can be fixed at the left endpoint, transporting the lattice in that change of coordinates. The constant of the magnetic potential in (3.12b) does not enter the field strength. If one were to specify a separate flat connection with Wilson line, that would be additional data outside the metric and Maxwell tensor problem. We never need a single global gauge potential for a magnetic ring.

## 1. The mechanical equations

On the principal orbits define

```math
\tau=\tfrac14\log(y/(1-y)),\quad
 u=\log(P/\Gamma),\quad v=\log Q,\quad z=u-v/2,\qquad
 \dot{\ }=P\,d/dy .
```

A rotating solution has $`Q>0`$ there. Define

```math
\begin{aligned}
 T&=\dot z^2+\tfrac34\dot v^2+4e^{-v}\dot\chi^2,\\
 V&=e^u(Q+4\chi^2+4C^2/Q+J^2/Q^2)=e^z W(v,\chi;c,\beta).
\end{aligned}
```

The equations are the Euler–Lagrange equations for $`T-V`$ with

```math
T+V=16,\qquad 2\ddot z=-V,\qquad \dot\omega=-\tfrac12\partial_\beta V. \tag{2}
```

For a direct derivation, divide (3.14) of the source by $`\Gamma Q^2/P`$ and use $`(P')^2+16P=16`$. Then multiply (3.13a) by $`P^2/(\Gamma Q)`$ to get $`\ddot v-2\ddot u+T-16=0`$. This gives the $`u`$ equation $`2\ddot u-\ddot v+V=0`$. The $`\chi`$ equation is $`\ddot\chi-\dot v\dot\chi+Q\partial_\chi V/8=0`$. Finally $`-3P/\Gamma`$ times the left side of (3.13b) is twice the $`u`$ equation plus $`2\ddot v-\ddot u+4\dot\chi^2/Q+\partial_v V`$, the $`v`$ equation at fixed $`u`$. This also proves the converse.

In particular translations $`\tau\mapsto\tau+a`$ preserve the local equations, leaving $`c,\beta`$ fixed. In the original variables they replace $`y`$ by

```math
Y=\frac{k y}{1+(k-1)y},\qquad k=e^{4a}>0,
```

compose $`Q,\chi,\omega`$ with $`Y`$, and send $`\Gamma`$ to $`(\Gamma\circ Y)/Y'`$. We use this to compare solutions of the equations. It need not be a symmetry of a fixed smooth quotient.

## 2. Regular germs and both kinds of axis

For a ring the same rod collapses at both ends. Hence either $`Q>0`$ at both ends or $`K`$ is parallel to the rod and $`Q`$ vanishes simply in $`y`$ and $`1-y`$ respectively. The simplicity follows from a smooth polar axis and the simple zero of $`P`$. Scalars are smooth in these endpoint variables. We give the local uniqueness arguments explicitly so exceptional choices of $`c,\beta,\lambda`$ or zeros in the electric data require no genericity assumption.

First suppose $`Q(0)>0`$. The smooth germ is uniquely and analytically determined by

```math
\Gamma(0)>0,\ Q(0)>0,\ \chi(0),\ c,\ \beta . \tag{3}
```

Indeed take $`X=(\Gamma,g,Q,r,\chi,m)`$, with $`g=\Gamma', r=Q',m=\chi'`$. Write (3.13) of the source as $`yX'=F(y,X)`$. At $`y=0`$ the entries for the three values vanish identically, and the entries for $`g,m`$ are

```math
-g+\tfrac14(Q-8\Gamma+8\chi^2/3+4C^2/(3Q)),
 \qquad -m-\frac{Q\chi+C(4\lambda\chi/\sqrt3+J/Q)}{4\Gamma}.
```

The entry for $`r`$ there is $`-2Q F_g/\Gamma`$, where $`F_g`$ denotes the entry just given for $`g`$. Consequently $`g,m`$ are fixed, and (3.14) fixes $`r`$ since its coefficient is $`-4Q\Gamma`$. The derivative matrix of $`F`$ in $`X`$ at this point has characteristic polynomial $`x^4(x+1)^2`$.

Now suppose $`Q(0)=0`$. Necessarily $`C(0)=J(0)=0`$, by (3.3) and (3.5) of the source, since $`K`$ vanishes. This fixes $`c,\beta`$ in terms of $`\chi_0=\chi(0)`$. Put

```math
Q=yA,\quad \chi=\chi_0+y f,\quad
 X=(\Gamma,g,A,r,f,m),\quad g=\Gamma',\ r=A',\ m=\chi'.
```

Then $`C=O(y), J=O(y^2)`$ as analytic expressions in $`y,f`$. In $`yX'=F`$ the two entries $`F_g,F_m`$ are

```math
\begin{aligned}
 F_g&=\frac{-P'g+Pg^2/\Gamma+Q-8\Gamma+8\chi^2/3+
 (4/3)(C^2+P\Gamma m^2)/Q}{4(1-y)},\\
 F_m&=\frac{m(PQ'/Q-P')-[Q\chi+C(4\lambda\chi/\sqrt3+J/Q)]/\Gamma}{4(1-y)}.
\end{aligned}
```

They extend analytically with $`F_m(0,X)=0`$. The $`f`$ entry is $`m-f`$ and the $`r`$ entry is

```math
-2r-gQ'/\Gamma-2A F_g/\Gamma+Qg^2/\Gamma^2-4m^2 .
```

Thus at most $`\Gamma(0), A(0),\chi_0,m(0)`$ are free, with $`A(0)>0`$. The other initial entries follow successively from $`f=m,F_g=0,F_r=0`$. The characteristic polynomial is $`x^3(x+1)^2(x+2)`$. These counts impose only necessary equations in this case.

In both charts, the claimed analytic dependence and uniqueness among smooth germs follow directly. For $`F(0,X_0)=0`$ let $`M=F_X(0,X_0)`$ and write $`X=X_0+yH`$. The equation becomes
$`yH'=(M-I)H+b+yG(y,H)`$ with analytic $`G`$ and $`b=F_y(0,X_0)`$. For bounded $`H`$ this is equivalent to

```math
H(y)=\int_0^1 s^{-M}[b+syG(sy,H(sy))]\,ds .
```

The matrix factor is integrable with at most logarithmic powers for real data, by the displayed eigenvalues. Locally in complex parameters it admits an integrable majorant by a matrix exponential contour enclosing the spectrum to the left of $`\Re x=1/2`$. In a fixed ball about the constant solution at zero this is a contraction on a small disk, and also on a real interval, by the explicit small factor. The same charts work at the other end using $`1-y`$. In the positive-$`Q`$ chart the constraint imposed at the endpoint persists by the conservation identity following (3.14) of the source, valid in the interior and continuous at the endpoint.

## 3. Angular identifications and dimension

Fix the additive shear so $`\omega(0)=0`$. The shift is finite even for a vanishing $`K`$ by the orders of $`J,Q`$ just proved. A primitive rod generator of period $`2\pi`$ must have squared norm $`\Gamma(0)y+O(y^2)`$ at the left end, and similarly at the right. This follows by integrating $`\sqrt{\Gamma/P}`$ for radial distance.

If $`K`$ vanishes, the rod is a multiple of $`\partial_{\phi^1}`$ and its multiplier squared is $`\Gamma(0)/A(0)`$. This must equal $`\Gamma(1)/A_+`$, where $`A_+=\lim_{y\to1} Q/(1-y)`$. Under the translation of Section 1 these ratios are multiplied by $`k^{-2}`$ and $`k^2`$. Hence at most one translation is balanced. Moreover $`A(0)`$ is multiplied by $`k`$, $`\Gamma(0)`$ by $`1/k`$ and $`m(0)`$ by $`k`$. The three labels $`\Gamma(0) A(0),m(0)/A(0),\chi_0`$ determine the entire germ up to translation. This leaves at most three balanced local parameters.

If $`Q`$ is positive at the ends, the two necessary conditions are

```math
\omega(1)-\omega(0)=0,\qquad
 D_-:=\Gamma(0)\sqrt{Q(0)}=\Gamma(1)\sqrt{Q(1)}=:D_+. \tag{4}
```

Indeed (1) gives the kernel directions of the two angular matrices and then a common rod multiplier $`D_-/2`$ on $`\partial_{\phi^2}`$. Under translation the two $`D`$'s are multiplied by $`1/k`$ and $`k`$. Thus the four labels

```math
(Q(0),\chi(0),c,\beta) \tag{5}
```

determine a balanced germ uniquely, if one exists. Varying only $`\Gamma(0)`$ in (3) is exactly the translation just used.

In either case the lattice has at most two further parameters. After the primitive rod is fixed, choose a second independent generator. Its two real components suffice, with only discrete changes from adding integral multiples of the first or reversing signs. This includes a possible helical identification. Changes in the zero of $`\omega`$ have already been absorbed into that description. Additional global smoothness or flux restrictions can only reduce this count.

It remains to exclude an open set in (5) admitting smooth balanced rings. This is enough for the smooth-family assertion. Indeed one can work locally with a fixed marking of the two axial circles, the primitive rod and its orientation, and smooth coordinates for the second lattice generator. The displayed labels plus the latter two real coordinates distinguish solutions in any pairwise inequivalent family. A smooth injection from an open parameter set of dimension greater than the number of labels is impossible by the constant rank theorem at a point of maximal rank. In equal dimension there must be a full-rank patch. Thus even if a six-parameter family had exceptional subfamilies, it would have a patch with $`Q(0)>0`$ and local smooth coordinates (5) plus the two lattice parameters. If $`Q(0)=0`$ everywhere the previous count already suffices.

## 4. A fixed end value on an open family

Suppose such a patch exists. Fix any nonzero $`c`$ in its range and fix the two lattice labels. We obtain an open set in

```math
\mathcal U=\{(q,x,\beta):q>0,\quad x,\beta\in\mathbb R\},\qquad
 q=Q(0),\quad x=\chi(0).
```

We claim the common $`D`$ in (4) is constant locally on that set.

Indeed $`z=4\tau+\log(4/D_-)+o(1)`$ at the left and $`z=-4\tau+\log(4/D_+)+o(1)`$ at the right. Smoothness in $`y`$ gives exponentially small corrections and the corresponding differentiated expansions. They are locally uniform for a family by the endpoint charts. By (2),

```math
\int_{\mathbb R} V\,d\tau=16,\qquad
 \int_{\mathbb R}(T-V-16)\,d\tau=-32 .
```

Vary the second identity at fixed $`c`$ and integrate by parts using the Euler–Lagrange equations. The momenta for $`v,\chi`$ vanish at both ends and the $`z`$ term gives

```math
0=8\,\delta\log(D_-D_+)
   -\delta\beta\int_{\mathbb R}\partial_\beta V\,d\tau .
```

The integral is zero by (2) and the same-rod condition. The equality of the two $`D`$'s proves the claim. Denote their fixed positive value by $`D_*`$.

## 5. Why the open family must extend

This step deals with the possibility that the endpoint equations hold identically on some separate open branch. Keep $`c`$ and $`D_*`$ fixed. For **all** data in $`\mathcal U`$ start the left germ with $`\Gamma(0)=D_*/\sqrt q`$. The germ extends to every finite $`\tau`$ and depends analytically on the data there. Indeed $`T\le16`$ bounds $`\dot z,\dot v`$ and bounds $`\dot\chi`$ on every finite interval where $`v`$ stays bounded. Thus the regular mechanical equations have no finite-time escape. The same applies to the right chart.

Call a datum good if the solution is smooth on the right with $`Q(1)>0`$, $`D_+=D_*`$ and the same rod. We show that the interior of the good set is closed in $`\mathcal U`$.

**Compactness at the right end.** Take any sequence of good data converging in $`\mathcal U`$. All finite-time data stay bounded locally uniformly. Put $`d_*=\log(4/D_*)`$. Since $`\ddot z\le0`$, $`|\dot z|\le4`$ and $`z+4\tau\to d_*`$,

```math
z\le d_*-4\tau,\qquad
 \int_0^\infty (16-\dot z^2)\,d\tau
 \le 8(d_*-z(0)).
```

Here $`z(0)`$ means $`\tau=0`$, the midpoint. This controls $`\int_0^\infty\dot v^2`$ uniformly. Thus $`|v(\tau)|\le C(1+\sqrt\tau)`$ for $`\tau\ge0`$ by Cauchy–Schwarz, and the kinetic bound then gives $`|\chi(\tau)|\le C\exp(C\sqrt{1+\tau})`$. Since $`W`$ is a finite sum of powers of $`e^{v/2}`$ times polynomials in $`\chi`$, we have

```math
0\le V\le C\exp(-4\tau+C\sqrt{1+\tau}).
```

Now $`4+\dot z=\tfrac12\int_\tau^\infty V`$ decays exponentially, uniformly. By (2) so do $`|\dot v|`$ and $`|\dot\chi|`$, allowing a smaller exponent to absorb the subexponential factor. Hence $`v(+\infty),\chi(+\infty)`$ stay in a compact set. This bounds $`Q(1)`$ above and away from zero and fixes $`\Gamma(1)`$ from $`D_*`$. It excludes a loss of the positive-$`Q`$ chart.

**Analytic matching.** Record $`(z,v,\chi,\dot z,\dot v,\dot\chi,\omega,\beta)`$ at $`\tau=0`$ from each side, choosing zero for $`\omega`$ at the respective starting axis. At fixed $`c,D_*`$ each record is an analytic function of three labels, either the incoming ones or $`(Q(1),\chi(1),\beta)`$. For example $`\omega`$ follows from an analytic integrand in $`y`$ in either endpoint chart. The right map is injective and an immersion. Equality of records implies equality by ODE uniqueness. A variation with zero record vanishes by the linearized ODE at every finite time and hence in the endpoint data by regular dependence on the right. The right image is therefore an analytic submanifold locally in a chart about any fixed right datum.

If incoming interior points approach a limit in $`\mathcal U`$, compactness gives a matching limiting right datum. It is unique, and all right data of nearby good points must be close to it by the same compactness argument. Take local analytic equations for the right image at this datum and compose with the left record. On a connected neighborhood of the limiting incoming point these analytic functions vanish on a nonempty open set, since the approaching points are interior points. Thus they vanish throughout a smaller neighborhood, with the matching right data in the chosen chart. This proves closedness of the interior. Since $`\mathcal U`$ is connected, an open branch would imply goodness on **all** of $`\mathcal U`$, with locally analytic dependence at both ends.

## 6. Contradiction at the magnetic ring

Let $`\epsilon=\operatorname{sgn} c`$, $`q=2|c|/\sqrt3`$. At $`x=\beta=0`$ there is the balanced constant solution

```math
Q=q,\qquad \Gamma=q/4,\qquad \chi=0,\qquad
 c=\epsilon\sqrt3\,q/2,\qquad \omega=0 ,
```

as direct substitution shows. The balanced solution with these labels must be this one by Section 3. If $`D_*\ne q^{3/2}/4`$ this already contradicts goodness for these labels. Otherwise the continued family passes through the magnetic solution and we can vary the data there.

Vary $`x,\beta`$ independently, keeping $`q,c`$ fixed. Write $`\xi=\delta\chi`$, $`b=\delta\beta`$. The variations of the metric functions drop out of the electric equation at this background. Linearizing (3.13c) of the source and (4) gives

```math
[y(1-y)\xi']'+\nu\xi+\frac{c}{q^2}b=0,\qquad
 \nu=4+2\epsilon\lambda,\qquad
 \int_0^1 (b+4c\xi)\,dy=0 . \tag{6}
```

For $`b=1`$, integration of the first equation with smooth ends and use of the second give $`\nu=4c^2/q^2=3`$. For $`b=0,\ \delta x=1`$ there must then be a nonzero smooth solution of the homogeneous equation at eigenvalue three. This is impossible. The shifted Legendre polynomials are eigenfunctions for $`-[y(1-y)\partial_y]'`$ with eigenvalues $`j(j+1)`$, none equal to three. Two integrations by parts with vanishing endpoint flux give orthogonality of $`\xi`$ to all these polynomials, hence to all polynomials. Density forces $`\xi=0`$.

This contradiction excludes the full-rank patch at every fixed Chern–Simons coupling. A patch supported only at $`c=0`$ already lacks one of the four labels (5). The vanishing-$`K`$ branch was counted separately. The upper bound of five follows without assuming the two-end shooting equations always have full differential rank.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
