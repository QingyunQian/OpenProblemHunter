# A conditional Cauchy gluing criterion and a planar light-front singlet test

The endpoint phases and continuation intervals are prior results. In the comparison of (13) with GSY (1.5), the energy ratio in (13) already occurs in Jain et al. (83) under λ_B = ν + 1, with the branch convention in (84). The contribution is the criterion in terms of the reduced jump and its direct planar test.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9343#issuecomment-8107991362) identifies [Gabai, Sandor and Yin, Sec. 4.3, (4.24), Fig. 7 and following (4.31)](https://arxiv.org/abs/2205.09144) for both monodromies and continuations, and [Jain et al., (83)–(84)](https://arxiv.org/abs/1404.6373) for the ratio.

The transverse $`+i0`$ fixes a lift of the real fraction interval. It does not by itself fix the continuation of a matrix element in a light-front basis. The missing datum is a **boundary jump of the reduced interaction kernel**, including its phase-space measure. Here is a sufficient field-theory criterion and a sheet-by-sheet construction. It derives the jump without assuming that the on-contour amplitude is analytic, or moving an integration contour through a presumed analytic continuation of that unknown.

I use the conventions of [Gabai, Sandor and Yin, Eqs. (3.13), (3.23)–(3.26)](https://arxiv.org/pdf/2205.09144). I first take $`m>0`$ and incoming $`x`$ strictly between the endpoints, with incoming sign $`a`$ fixed. The coincident endpoint case is addressed below. Write

```math
L=y_-,\quad R=y_+,\quad Y=y(1-y),\quad
 \ell(z)=\sqrt{s z(1-z)-m^2+i0},\qquad q^2=sY-m^2 .
```

On the real integration interval $`\ell`$ is positive in $`(L,R)`$ and positive imaginary outside. Let $`b=\pm1`$ index the chosen boundary value $`q=b\ell(y)`$, including outside the physical window.

## 1. Conditions to check on the Hamiltonian reduction

Keep the energy boundary value $`s+i0`$ understood. These conditions allow internal channel matrices. After counterterms and the elimination of any other sectors, test the following.

1. The outgoing LS solution is selected by limiting absorption, or equivalently by specified scattering data with no homogeneous ambiguity. Separate the supported forward distribution and keep the induced source it produces in the equation for the ordinary part $`T_b`$. On open real arcs excluding $`0,L,x,R,1`$ the reduced equation has the form

```math
T_b(y)=H(y,b\ell(y))+
 {\rm PV}\int_0^1 dz\sum_{c=\pm}
 \left[\frac{K_c(y,b\ell(y);z)}{z-y}+B_c(y,b\ell(y);z)\right]T_c(z).
 \tag{1}
```

The incoming labels are suppressed. Any forward principal value in $`T_c`$ is paired as a distribution. The prescription for the moving pole is the symmetric principal value, which must be checked separately from the transverse $`+i0`$.
2. For external $`(y,q)`$ off the integration contour the right side without PV at $`z=y`$ is holomorphic on the kernel domain of the mass-shell curve, excluding external poles and pinches. It suffices that its vertices, source and regular terms be holomorphic in that external variable and the contour integral locally normally convergent there, after combining any required subtractions. Near the open arcs the coefficients have the usual smoothness in the integration variable for the Cauchy boundary formula. The solution may have locally $`L^p`$ traces with $`p>1`$. These are conditions on the reduced propagators, vertices and real-axis solution, without a hypothesis of holomorphic traces. For an eliminated channel one must check its resolvent and contour pinches too.
3. The on-contour residue is diagonal in transverse sign,

```math
K_c(y,b\ell(y);y)=\delta_{bc}D_b(y),
```

with $`D_b`$ a holomorphic matrix germ continuing along the paths used, and $`I\pm i\pi D_b`$ invertible. For the simple endpoint formulas below the same $`D_b`$ germ is used on the physical and adjoining unphysical arcs, single valued near the endpoint. Only the integer label $`b`$ refers to the regulated lift. One may stack the two rows and use the full residue matrix if they mix, inserting the sheet-interchange permutation on return.
4. For the regular endpoint conclusion it suffices that $`\int |T_c(z)|\,dz/|\ell(z)|`$ be locally finite there. Near either endpoint $`e`$, allow the Cauchy numerator to be bounded by a constant times $`1+|q|/|\ell(z)|`$ and the regular kernel by a constant times $`1+1/|\ell(z)|`$. Require no additional source singularity there.

The conditions have content beyond the two-body dispersion relation. For example an additional channel with a moving threshold singularity cannot be treated as an analytic contact term. None of the conclusions below requires a general locality theorem for semi-infinite gauge strings.

## 2. Boundary values and analytic charts

Form the **unmodified off-contour right side** $`C(y,q)`$ of (1), integrating on the fixed real interval. Its $`+`$ and $`-`$ traces from the upper and lower half $`y`$ planes, using a local lift through $`q=b\ell(y)`$, are

```math
C^\pm(y,b\ell(y))=(I\pm i\pi D_b(y))T_b(y). \tag{2}
```

This follows from $`1/(z-y\mp i0)={\rm PV}(1/(z-y))\pm i\pi\delta(z-y)`$. Thus the analytic charts adjoining the arc are

```math
T_b^\pm(y)=(I\pm i\pi D_b(y))^{-1}C(y,q_b(y)). \tag{3}
```

The two traces agree by (2), including in distributions. They glue holomorphically across the open arc. For example their piecewise $`\bar\partial`$ is the boundary difference times a line distribution and hence zero. Local integrability follows from the Cauchy transform estimates or directly by integrating its absolute kernel over area.

This is a practical domain construction. Start with the two lifts of the kernel domain off $`[0,1]`$, remove the singularities of the source, inverse jump matrices and all unaccounted kernel pinches, then attach the normalized charts across every admissible open arc. Continue them by overlap, carrying along any previously acquired left matrix multiplier. This gives the guaranteed domain on the path surface. Removability of extra excluded points is a further dynamical question. With a rational kernel having no other singularities and constant invertible jump factors this gives continuation along all finite paths avoiding $`0,1,L,R,x`$, with the endpoint completions below. At a regular crossing one must use (3), since the raw $`C`$ has the wrong boundary value.

In particular continue from the physical interval **above $`L`$** to $`(0,L)`$ and **below $`R`$** to $`(R,1)`$. Indeed the slopes of $`sY-m^2`$ at $`L,R`$ have opposite signs, so those paths give $`q=b i\sqrt{m^2-sY}`$ in both cases. The matched normalization in (3) is unchanged on the upper path at $`L`$, and on the lower path at $`R`$. The continued values thus equal the real off-window LS solution. This last identification is stronger than merely specifying the square root.

For a counterclockwise circuit based in the physical window the return formulas are

```math
\begin{aligned}
 T_b^{\circlearrowleft L}&=(I-i\pi D_b)^{-1}(I-i\pi D_{-b})T_{-b},\\
 T_b^{\circlearrowleft R}&=(I+i\pi D_b)^{-1}(I+i\pi D_{-b})T_{-b}.
 \end{aligned} \tag{4}
```

For the first path start above, pass through the left outer arc using (3) to change to the lower chart, and return below with the sign of $`q`$ reversed. The raw lower trace is now $`(I-i\pi D_{-b})T_{-b}`$. For the second path start below and return above. These derivations fix the matrix order. A second circuit at the same endpoint cancels the first multiplier after sheet interchange. Circuits about *different* endpoints need not cancel. If the residue differs between arcs, (2)–(3) still give the transition by matching the two analytic charts using their respective matrices. The simplified (4) is specific to condition 3.

## 3. Endpoint regularity without assuming equal one-sided limits

Near one endpoint the matched function is now single valued on a punctured disk in $`u=\sqrt{y-e}`$ because the two-turn monodromy is trivial. It is removable there under condition 4. Here is a useful estimate that does not assume continuity of the solution at the branch.

Write $`r<|y-e|<2r`$ and $`\rho(z)=\sum_c |T_c(z)|/|\ell(z)|`$. Integrate absolute values over this annulus on each chart. For $`|z-e|\le4r`$, the integral of $`1/|z-y|`$ over its area is $`O(r)`$, and the remaining numerator times the density is bounded by $`O(\sqrt r)\rho(z)`$. For $`|z-e|>4r`$ the resulting integrated bound is $`O(r^2)\rho(z)/\sqrt{|z-e|}`$ locally. The first contribution is $`o(r^{3/2})`$ by absolute continuity and the second is $`o(r^{3/2})`$ by dominated convergence after division by $`r^{3/2}`$. Regular terms and distant sources give $`O(r^2)`$. All chart matrices are bounded. Thus the area mean is $`o(r^{-1/2})`$. In the $`u`$ annulus of radius $`\sqrt r`$ the mean obeys the same estimate by the Jacobian. A Laurent coefficient of order $`-j`$ for $`j\ge1`$ is bounded by a constant times $`r^{j/2}`$ times this mean (average the contour coefficient over radii). Every negative coefficient vanishes.

In particular the endpoint value on a continued sheet is finite. Taking that limit of (4) relates the physical $`+`$ and $`-`$ values by the indicated multiplier. The bare labels need not agree. This argument also explains why singular coefficients of the off-shell transverse momentum can coexist with finite on-shell values.

## 4. The planar singlet test

Write $`Z=z(1-z)`$. In this channel insert the classical vertex of (3.13) of the source in its renormalized equation (3.25). The factor $`(P^+)^2Z/(4\pi i\ell(z))`$ from the transverse resolvent is essential. The singular part of the integrand, before multiplying $`T_c(z)`$, becomes

```math
-\frac{\lambda}{4}\frac{1}{z-y}
       \left[c+\frac{q Z}{Y\ell(z)}\right].
 \tag{5}
```

The mass term is regular at $`z=y`$ away from the distinguished points and is locally $`O(1/|\ell(z)|)`$ near either root. Equation (5) has exactly the endpoint bound used above and gives

```math
D_b=-b\lambda/2,\qquad
 \kappa=\pi\lambda/2,\qquad
 \nu=\frac{2}{\pi}\arctan\kappa .
```

Here $`\nu`$ is the dimensionally reduced coupling $`\widetilde\lambda`$ in the conventions of the source. In particular (4) yields

```math
M_L(b)=\frac{1-ib\kappa}{1+ib\kappa}=e^{-ib\pi\nu},
 \qquad M_R(b)=M_L(b)^{-1}. \tag{6}
```

The first equality reproduces (4.24) of the source. The other endpoint has the opposite transition. Two circuits about different roots in succession give a phase $`e^{\mp 2ib\pi\nu}`$, with sign depending on order. Expanding (6) gives $`1\mp ib\pi\lambda+O(\lambda^2)`$ for $`L,R`$ respectively, so the first phase effect on a Born term of order $`\lambda`$ occurs at one loop.

Away from $`0,1,x`$ there are no other external kernel singularities in (5) and its rational mass term. Normal convergence at the integration ends must use their **sum**. For example as $`z\to0`$ the leading terms of $`m/(zy)`$ and $`ic\ell(z)/[Z(z-y)]`$ inside the vertex cancel for $`c=-1`$. The analogous cancellation at $`z\to1`$ is for $`c=+1`$. The more singular solution on the corresponding sign then has an extra integration power of $`z`$ or $`1-z`$. This check is important for fractional endpoint powers.

### Physical input and recovery of the light-front expression

For the test use the covariant angular structure of [Gabai, Sandor and Yin](https://arxiv.org/pdf/2205.09144), following the proposal of [Jain et al.](https://arxiv.org/abs/1404.6373). I keep the energy-dependent scalar term open initially. Analyticity in the outgoing variable alone does not determine a function of $`s`$. Sec. 5 fixes this term directly from the reduced equation and explains a discrepancy with the literal ratio in (1.5). No off-window amplitude is an input.

Use $`v=\sqrt{1-4m^2/s}`$, $`k=\sqrt s\,v/2`$, and define the outgoing angle by

```math
\cos\beta=(1-2y)/v,\qquad \sin\beta=-q/k .
```

Use $`(x,p,\alpha)`$ for the corresponding incoming data. For real angles in $`(-\pi,\pi)`$ put

```math
\omega(\beta)=\arg(2m\cos\beta+i\sqrt{s}\sin\beta),
 \qquad N_0(y)=(2sY)^{-1/2}.
```

Here $`N_0`$ is the two-particle light-front normalization in the center of mass. To relate the bases use the standard light-front boosts on each open angle arc, with the same spin $`h`$ for particle and antiparticle and no other angle-dependent rephasing. The difference between a rotated longitudinal boost and the pair of axial boosts is a rest rotation. Explicitly $`L_2^{-1}(v_2)L_1^{-1}(v_1)R(\beta)L_1(v)`$ fixes the rest momentum for velocities $`v_1=v\cos\beta`$, $`v_2=v\sin\beta/\sqrt{1-v_1^2}`$. Its spatial rotation has cosine and sine

```math
\frac{(\sqrt{1-v^2}\cos\beta,\ \sin\beta)}{\sqrt{1-v^2\cos^2\beta}} .
```

This gives $`\omega`$ above. The opposite particle contributes the same angle dependence up to an additive constant. Thus the two-body phase on each arc has slope $`2h\,d\omega`$ and allows independent constants at the string-direction seams. Use the in/out phase convention of (3.29)–(3.32) of the source, so the outgoing factor is $`e^{-i\phi(\beta)}`$.

Set the constant for $`\beta>0`$ to zero. At $`L`$, $`b=+`$ has $`\beta=0^-`$ and $`b=-`$ has $`\beta=0^+`$. The covariant angle function has the same boundary value there at fixed interior incoming direction. By (6) the negative-arc constant is $`\pi\nu`$ modulo $`2\pi`$. At $`R`$ the two angles are $`-\pi`$ and $`\pi`$. Periodicity of the covariant function and the second relation in (6) now require

```math
e^{i(4\pi h-\pi\nu)}=e^{i\pi\nu}.
```

Take the continuous spin branch through $`h=1/2`$ at zero coupling. This fixes

```math
2h=1+\nu,\qquad
 \phi(\beta)=(1+\nu)\omega(\beta)+\pi\nu\,{\bf1}_{\beta<0}.
 \tag{7}
```

If an endpoint value happens to vanish, the same comparison holds at generic incoming data and then by continuity.

With $`E=\sqrt s`$ and scalar coefficient $`D(s)`$ the ordinary light-front part is consequently

```math
T_b(y)=N_0(x)N_0(y)e^{i\phi(\alpha)-i\phi(\beta)}
 (-4iE\sin\pi\nu)
 \left[\cot\frac{\beta-\alpha}{2}-iD(s)\right].
 \tag{8}
```

On complex paths the angle functions here have a direct prescription. Continue the constant of the starting arc, replace $`\omega`$ by

```math
\frac1{2i}\log\frac{m(1-2y)-iq}{m(1-2y)+iq}
```

with logarithm lifted continuously from that arc, and use the cosine and sine above in the half-angle cotangent. Never recompute a principal logarithm at each point. The product of the two arguments before division is $`(s-4m^2)Y`$. Thus besides the moving forward pole the extra finite singular locations of these powers are $`0,1`$. This gives the angle dependence of (4.27)–(4.31) of the source, with the continuation to both outer intervals fixed by Sec. 2. In particular near zero on the regulated $`+`$ lift the outgoing multiplier in (8) scales as $`y^{\nu/2}`$ and on the $`-`$ lift as $`y^{-1-\nu/2}`$. Near one the roles reverse. Together with the endpoint cancellations in the kernel these give local normal convergence at the two integration ends for $`|\nu|<1`$. Equation (8) also obeys the weighted threshold integrability of Sec. 1.

## 5. Fixing the energy-dependent term from the planar LS equation

Here I solve for $`D(s)`$ directly. The input is the **function-part** equation (4.22) of the source, including its forward-distribution correction $`f(\lambda)=\sin(\pi\nu)/\pi`$ to the Born coupling. I work in the center of mass $`(P^+)^2=s/2`$ and the class where, after the isolated forward principal part is removed, the transformed density below is square integrable on the finite contours. This latter sufficient condition controls the ends at $`0,1`$. The solution satisfies it. The result also checks the constant in the printed covariant formula.

Set

```math
r^2=\frac{E-2m}{E+2m},\quad 0<r<1,\quad
 X=e^{i\beta},\quad A=e^{i\alpha},\quad
 t(X)=\frac{X^2-r^2}{X}T_b(y) .
```

Use $`Z`$ now for the intermediate angular variable analogous to $`X`$, and write $`Y_z=z(1-z)`$. Then

```math
\begin{aligned}
 y&=\frac12-\frac{r(X+X^{-1})}{2(1+r^2)},&
 Y&=\frac{(X^2-r^2)(1-r^2X^2)}{4(1+r^2)^2X^2},\\
 \frac{m(1-2y)+iq}{Y}&=\frac{4ErX}{X^2-r^2},&
 \frac{m(1-2y)-iq}{Y}&=\frac{4ErX}{1-r^2X^2}.
 \end{aligned}
```

The sum of mass and pole terms in the bare vertex, before its overall coupling, is

```math
\frac{[m(1-2y)+iq]/Y-[m(1-2z)-ic\ell(z)]/Y_z}{z-y}
 =
 \frac{8E(1+r^2)XZ(X+r^2 Z)}
 {(X^2-r^2)(1-r^2 Z^2)(Z-X)} .
```

In particular there is **no** pole at $`Z=1/X`$ for an opposed transverse sign. The measure has $`dz/\ell(z)=-c\,dZ/(iEZ)`$. Orient the $`c=-`$ path in increasing $`z`$, from $`r`$ to $`1`$, along the upper unit semicircle to $`-1`$, then to $`-1/r`$. Orient the $`c=+`$ path in decreasing $`z`$, from $`-r`$ to $`-1`$, along the lower semicircle to $`1`$, then to $`1/r`$. Let $`\Gamma`$ be their sum. Substitution in (4.22) gives

```math
\begin{aligned}
 t(X)&=p_0\left(\frac1{A-X}-\frac{\gamma}{A}\right)
       +\frac{\lambda}{2}{\rm PV}\int_\Gamma
           t(Z)\left(\frac1{Z-X}-\frac{\gamma}{Z}\right)dZ,\\
 \gamma&=\frac1{1+r^2},\qquad
 p_0=-\frac{16\sin(\pi\nu)(1+r^2)^2 A^2}{E(1-r^2 A^2)} .
 \end{aligned} \tag{9}
```

The pole $`1/(A-X)`$ on the curve is a principal value too. For example the decomposition producing the subtraction is $`(X+r^2Z)/[(1+r^2)Z(Z-X)]=1/(Z-X)-\gamma/Z`$.

Call the off-curve right side $`J(X)`$. Its left and right traces in the oriented variable are $`J^\pm=(1\pm i\kappa)t`$. Also

```math
J(0)=-r^2 J(\infty). \tag{10}
```

This follows directly from both subtractions in (9). To remove the jump take

```math
U(X)=\frac{X^2-r^2}{1-r^2 X^2},\qquad
 W(X)=\exp[-(\nu/2)\log U(X)] .
```

Each directed cut joins a zero to a pole. Take the logarithm with left minus right boundary difference $`-2\pi i`$ on each. Such logarithms can be defined separately for the ratios $`(X-r)/(X+1/r)`$ and $`(X+r)/(X-1/r)`$ with the indicated cuts, adding the constant for their product. The traces of $`W`$ have ratio $`e^{i\pi\nu}=(1+i\kappa)/(1-i\kappa)`$.

For clarity on the branch, on the upper semicircle take the left logarithm to be $`2i\omega(\beta)`$. It runs from zero to $`2\pi i`$. On the lower semicircle it is $`2i\omega(\beta)+2\pi i`$ by the jump along the real segment $`(r,1)`$. In the inside region the argument at zero is $`\pi`$, reached above the zero $`r`$ from this segment. In the outside region at infinity it is $`3\pi`$, reached on the upper side of $`(1,1/r)`$ where the argument is $`2\pi`$, then going above the pole $`1/r`$. In particular

```math
W(\infty)/W(0)=e^{-i\pi\nu}r^{2\nu}. \tag{11}
```


Now $`P=J/W`$ extends across the open arcs. It is removable at the cut ends and at $`\pm1`$ where arcs meet. Indeed for square-integrable densities on these finitely many smooth pieces the area mean of their Cauchy transform on a shrinking annulus of radius $`\delta`$ is $`O(\delta^{-1/2})`$. Split at distance $`4\delta`$ and use Cauchy-Schwarz in the near and far bounds as in Sec. 3. Division by $`W`$ costs at most $`O(\delta^{-|\nu|/2})`$, so the mean is $`o(1/\delta)`$. This excludes negative Laurent terms. The isolated forward pole has coefficient $`p_0`$ in $`t`$ with denominator $`A-X`$. To see the normalization, if the pole coefficient were $`p`$, the integral in $`J^\pm`$ would contribute $`\pm i\kappa p/(A-X)`$ plus terms regular to that order, by partial fractions or the local Cauchy formula. Comparing to $`(1\pm i\kappa)p/(A-X)`$ gives $`p=p_0`$. The square-integrable remainder is again removable after dividing out the jump and subtracting this pole. Since $`J`$ is bounded at infinity,

```math
P(X)=c_1/(A-X)+c_2,\qquad
 P(0)/P(\infty)=-e^{-i\pi\nu}r^{2+2\nu}. \tag{12}
```

Here (10)–(11) give the ratio. For nonzero coupling $`c_2=0`$ would force $`c_1=0`$, contradicting the forward pole.

Conversely these two conditions (pole coefficient and endpoint relation) suffice. Form $`J=WP`$ and $`t=J^+/(1+i\kappa)`$, then subtract the right side of (9) formed off the curve from $`J`$. The difference has no jump, its pole at $`A`$ cancels by the preceding comparison and the end and corner estimates remove the other exceptional points. It is constant by boundedness at infinity and zero by (10). This verifies the singular equation in this class. The zero-coupling limit is continuous.

Finally $`e^{-i\omega(\beta)}/\sqrt{Y}=2(1+r^2)X/(X^2-r^2)`$ on the physical arcs. The factor $`W^+`$ gives exactly the remaining outgoing phase in (7), with the two arcs related as stated. Therefore the rational part in (12) is proportional to $`\cot((\beta-\alpha)/2)-iD(s)`$, since the cotangent is $`i(X+A)/(X-A)`$. Its forward coefficient agrees with (8) by $`N_0(x)^2=1/[2E^2x(1-x)]`$ and $`p_0=-8E\sin(\pi\nu)N_0(x)^2(A^2-r^2)`$. The ratio at zero and infinity is $`-(1+D)/(1-D)`$. Thus

```math
\boxed{D(s)=\frac{1-B}{1+B},\qquad
 B=e^{i\pi\nu}\left(\frac{E+2m}{E-2m}\right)^{1+\nu}.} \tag{13}
```


**A convention check affecting the scalar term.** With the positive mass, positive real base and explicit phase in $`B`$ above, the literal ratio $`(1+B)/(1-B)`$ in the arXiv display (1.5) instead gives $`D(0\ {\rm coupling})=-E/(2m)`$. This would make the angle-independent Born coefficient $`2\pi s/m`$, whereas (4.5) and the direct vertex give $`8\pi m`$. Equation (13) gives $`D(0\ {\rm coupling})=-2m/E`$ as required. Equivalently in the partial-wave convention (4.32) the zero wave is $`\cos\pi\nu+i\sin\pi\nu\,D`$, so this distinction matters there too. I retain the analytic continuation, spin, nonzero partial waves and forward distribution of the singlet solution. The energy term here is fixed by (4.22), with this discrepancy stated explicitly. Using a different scalar energy input in (8) would leave the sheet transitions unchanged.

As a check, `check.py` integrates the original real-$`z`$ equation (4.22), subtracting the two simple principal parts and restoring their exact PV logarithms. At $`m=1`$, $`E=4`$, $`x=2/5`$, $`\nu=1/3`$ and $`a=+`$, test both outgoing signs at $`L/2`$, $`0.62`$ and $`(1+R)/2`$. With 64 nodes per interval the largest relative defect is below $`6\cdot10^{-15}`$ for (13), versus about $`0.9865`$ for the literal reciprocal ratio when it is used on **both** sides of the equation. The check also reverses the incoming sign and uses $`\nu=-2/5`$, with maximum defect below $`3\cdot10^{-14}`$ at 80 nodes. These numerical comparisons concern the stated LS convention.

## 6. Forward distribution and endpoints of the incoming range

Use the forward principal value for the cotangent. The separately supported covariant term is $`8\pi i E(\cos\pi\nu-1)\delta(\beta-\alpha)`$, with periodic angle understood. At interior $`x`$, $`|dy/d\beta|=|p|/E`$ at the forward point. Its light-front version is therefore

```math
8\pi i\,N_0(x)^2|p|(\cos\pi\nu-1)\,
          \delta_{ba}\,\delta(y-x).
```

It has no holomorphic continuation as a function. Its LS convolution contributes to $`H`$ in (1). For $`x=L`$ or $`R`$ use the incident limit with a specified side of the light-front basis seam, or smear first in incoming angle. The branch labels then describe the same momentum in different limiting frames. Keep the delta in the angle measure, since the fraction change is critical there. The ordinary part (8) has the forward cotangent pole in the uniformizing coordinate at the coincident endpoint, so the regular endpoint conclusion applies only after separating that singularity. In the general criterion an incoming endpoint requires the corresponding limiting-absorption trace or wave-packet limit, with any forward source singularity retained.

The construction identifies which part is kinematic, which follows from the principal-value Hamiltonian and which uses the physical amplitude. At finite rank or with additional channels, a numerical phase or a larger domain cannot be inferred just from $`s,m`$ and the two square roots. One must supply or derive the effective residue and check the singularity and convergence hypotheses. This is a sufficient kernel criterion, without an assertion that every finite-rank elimination satisfies the planar assumptions.

## 7. Coalescing thresholds in the massless kernel

Consider also the planar function-part equation with $`m=0`$, $`s>0`$ and fixed $`0<x<1`$, in the basis obtained from $`m\downarrow0`$ away from the seams. This case needs a separate endpoint statement. Here $`L=0`$, $`R=1`$ and the two nonphysical real intervals disappear. The square-root endpoints coincide with the singularities of the light-front normalization. The positive-mass argument about removable points at $`L,R`$ separated from $`0,1`$ can no longer be used.

The elementary changes of variables leading to (9) apply directly on the two open physical arcs at $`r=1`$. The oriented contour is now one counterclockwise circle. Use $`\gamma=1/2`$, $`W=1`$ inside and $`W=e^{-i\pi\nu}`$ outside. The ratio of the two traces is still $`(1+i\kappa)/(1-i\kappa)`$. With the same square-integrability condition on the **transformed** density after subtraction of its forward pole, the proof by division and removal on the circle gives

```math
P(0)/P(\infty)=-e^{-i\pi\nu},\qquad
D(s)=\frac{1-e^{i\pi\nu}}{1+e^{i\pi\nu}}=-i\tan(\pi\nu/2).
```

This calculation does not take a limit inside a moving PV integral. The physical formula (8) gives the same transformed density because the limiting arc constants are $`\omega=-b\pi/2`$, $`\phi_{+}-\phi_{-}=-\pi`$ and the pole fixes the overall coefficient as before.

In a chart starting on one of these arcs keep its phase constant. The cotangent is meromorphic in the angular variable, and $`Y^{-1/2}`$ now changes sign on going once around either fraction endpoint. Continuing the angular part exchanges the two transverse branches. The sign from the normalization agrees with the relative sign of the two real-arc phase factors. Thus in this basis continuation sends the ordinary $`T_b`$ to $`T_{-b}`$ at either endpoint without a further multiplier. The loop encloses both the threshold and the normalizing singularity. This gives the combined endpoint monodromy. An inverse square-root singularity of the ordinary answer in $`y`$ is allowed. At $`x=0,1`$ the light-front normalization itself is singular. The interior formula concerns wave packets away from zero longitudinal momentum and does not supply a separate zero-mode prescription.

For a direct check I used $`z=\sin^2(\pi u/2)`$ on the whole interval in (4.22), with analytic PV subtractions. For the two coupling and incident-sign choices in Sec. 5, 72 Gauss–Legendre nodes give a maximal relative defect below $`6\cdot10^{-15}`$ at $`y=0.10,0.62,0.83`$ over both outgoing signs. The check also tests $`T_+/T_-\to -1`$ at both ends.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
