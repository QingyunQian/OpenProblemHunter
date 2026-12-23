# A spherical time-symmetric equivalence and fixed-mass area construction in designer gravity

## Revised result

The radial construction and square completion give a spherical time-symmetric result under the falloffs below. General positivity would additionally require a regular Witten spinor, a suitable maximal slice and a full Nester charge calculation. Those inputs are not proved. The original session excerpt for the area construction is included in this same revision.

### Scope of positivity

For a general nonspherical implication we would have to assume existence and adequate regularity of the spinor and a transverse maximal slice for the actual $C^1$ superpotential, and equality of the renormalized spinor and Hamiltonian charges including all boundary terms. [Amsel et al., V.1](https://arxiv.org/abs/hep-th/0701038) do not by themselves justify passing a smooth parametrix to this regularity. [Section 3.5](https://arxiv.org/abs/2611.21722) deals with $`\Delta_-=1`$, and [Eq. A.11](https://arxiv.org/abs/1006.2387) does not cover the full cubic or slow regime. Without the induced frame factor the difference between the two proposed subtractions is $`r^3(P-1)^2`$, of order $`r^{3-4\Delta_-}`$ when the quadratic coefficient is nonzero. It need not vanish at $3/4$ and diverges below. We do not claim the extension for cubic interactions or unequal one-sided fifth-order terms at $3/5$. The spherical argument below uses neither a spinor nor that substitution. The [original selected activity record](trace/activity.json) is now in this pin alongside the construction. It is an excerpt, not a complete transcript.
**Spherical, time-symmetric statement.** The radial properties are equivalent. More precisely, in the positive case the Schwarzschild–AdS comparison already holds. In the other case spherical time-symmetric data have unbounded outermost area at one fixed positive mass. Thus including hairy stationary branches in a largest-area comparison does not repair the inequality.

We use the ordinary Einstein–scalar phase space of the question, with a regular real scalar potential, the vacuum expansion and differentiable falloffs of [Folkestad, §§3.1–3.2](https://arxiv.org/pdf/2502.01723). At the BF endpoint standard falloff means zero logarithmic source. For mixed data we use the stipulated two normalizable power laws without logarithms, including the intervening locally determined terms. As in the question $`A_{\rm stat}`$ denotes a largest stationary area, hence a finite area when it exists. No bound on the number of stationary branches is needed.

Set $L=1$ and use the mass units in which Schwarzschild has mass $`r_h+r_h^3`$. Write $F=1+r^2-\mu/r$ in $g=dr^2/F+r^2d\omega^2$. With $Y=rF$ and $`k=r\phi_r^2/2`$, the time-symmetric constraint is

$$
 Y'+kY=1-r^2 V(\phi). \tag{1}
$$

The planar equation will mean (1) with the constant 1 on the right deleted. We use it as an auxiliary linear equation even when its solution has a sign change.

## 1. Boundary normalization

We record the local superpotential needed at infinity. On each side of zero choose the increasing-away-from-zero germ $p$ with

$$
 2p_\phi^2-3p^2=V,\qquad p(0)=1,\qquad
 p=1+\tfrac{\Delta}{4}\phi^2+o(\phi^2).
$$

Use $`\Delta=\Delta_+`$ for standard data, including $\Delta=3/2$ at BF. In the mixed case put $`a=\Delta_-\in(1/2,3/2)`$, $b=3-a$, and use $\Delta=a$. Choose its free coefficient at order $3/a$ so that the integral curves

$$
 d\phi/d\log r=-2p_\phi/p \tag{2}
$$

have precisely the imposed relation between the two asymptotic coefficients. This fixes both one-sided germs. In the nonresonant case the coefficient of $`|\phi|^{3/a}`$ is $`a(b-a)f/6`$. Indeed its contribution to the second mode is $`6/(a(b-a))`$ times this coefficient times $`\operatorname{sign}(\alpha)|\alpha|^{b/a}`$.

Here are details of local existence and matching. On either ray $`x=|\phi|`$, write $p=1+x^2 z$. The equation for $xz'$ has right side

$$
 \sqrt{(V(\pm x)+3(1+x^2z)^2)/(2x^2)}-2z .
$$

At $x=0,z=\Delta/4$ the radicand is positive, the right side vanishes and its $z$ derivative is $3/\Delta-2$. For the fast branch this is nonpositive, and the regular power solution exists also for derivative zero. For the slow branch recursively solve below the positive indicial order and add the homogeneous term there. At an integer resonance one needs the compatibility condition for absence of logs. Equivalently, differentiating the superpotential equation gives for (2), with dot denoting log radius,

$$
 \ddot\phi+(3-\dot\phi^2/2)\dot\phi=V_\phi/p^2 .
$$

Together with $Y=r^3p^2$ this is the flat-slice domain-wall scalar equation. Through order $r^{-b}$ the asymptotic scalar recursion is the same as for the round boundary since curvature and tangential derivatives first enter at $`a+2>b`$. In particular a first logarithm in $p$ at order $3/a$ would give a nonzero logarithmic forcing at order $b$ in (2), producing a log at the free scalar order. This is excluded by the no-log expansion. At a compatible resonance lower powers can contribute a fixed shift to the second coefficient, but varying the free coefficient changes it by the nonzero slope just computed. These constructions give actual germs. After the indicated truncation write the remainder in $z$ as $x^\lambda u$ for $`\lambda=\max(0,3/\Delta-2)`$, including the chosen free term in the truncation. For the fast branch take the constant truncation. The equation is $`xu'=(3/\Delta-2-\lambda)u+O(x^\kappa)(1+O(u))+O(x^\lambda u^2)`$ for some $`\kappa>0`$. Integration from zero with the linear integrating factor is a contraction on a small interval in the norm $`\sup x^{-\kappa'}|u|`$, $`0<\kappa'<\kappa`$, on a fixed ball. This also gives the differentiated remainder. The two germs join $C^2$ at zero.

In spherical symmetry the Hamiltonian mass is

$$
 M=\lim_{r\to\infty}\{r+r^3p(\phi)^2-Y(r)\}. \tag{3}
$$

One check is to use the scalar surface variation $`\delta\mu-r^2 F\phi_r\delta\phi`$ in the above units (the second term is the boundary variation of the radial scalar gradient energy with lapse asymptotic to $`\sqrt F`$). The allowed expansion obeys $`r\phi_r=-2p_\phi/p+o(r^{-b})`$ in the mixed case. Also $`F=r^2p^2+O(1)`$ by (1), or substitution of the common asymptotic expansion. Hence the scalar term is $`\delta[r^3(p^2-1)]+o(1)`$, since $`2a>1`$. For fast falloff this check is immediate, including the finite quadratic term at BF. The integration constant vanishes on AdS. In the generic mixed case the finite terms are exactly $`a\alpha\beta+(b-a)W(\alpha)`$ in Folkestad (3.9), with $W'= \beta$. The variation check avoids any choice of convention for splitting off lower-power terms at a compatible resonance.

## 2. A finite-interval test

Use log radius $t$ and put $y=Y/r^3$ in the planar equation. For any length $`T>0`$ and piecewise smooth real path $`x:[-T,0]\to\mathbb R`$, solve

$$
 \dot y=-V(x)-(3+\dot x^2/2)y,\qquad y(-T)=0 . \tag{4}
$$

Paths are continuous. Test the following condition for endpoints $`x(0)`$ in a small open vacuum interval where the germ exists:

$$
                         y(0)\le p(x(0))^2 . \tag{5}
$$

There is no sign or monotonicity constraint along the trial path, and the interval length is free.

**If (5) fails**, append the exterior (2) from the endpoint at unit radius. The particular planar solution there is $r^3p^2$, as one verifies by differentiation. Thus the excess in $Y$ at the joining radius survives at infinity multiplied by $`\exp(-\int_1^\infty k)>0`$. Smooth the join and any corners in a compact interval. Uniform convergence of paths and $L^2$ convergence of their derivatives preserve the strict excess by the integrating-factor formula. We now have a fixed smooth profile on $`[s,\infty)`$, $`s>0`$, satisfying the boundary condition, whose planar solution from zero at $s$ has

$$
 B=\lim_{r\to\infty}(r^3p^2-Y_{\rm pl})<0 .
$$

The germ in these limits is used only near infinity.

Dilate the profile to $`\phi_\lambda(r)=\phi(r/\lambda)`$ and start (1) at $`Y(\lambda s)=0`$. The conformal boundary condition is preserved. Equation (3) gives exactly

$$
 M_\lambda(\lambda s)=\lambda^3 B+\lambda A,\quad
 A=s+\int_s^\infty(1-e^{-\int_u^\infty k})\,du<\infty .
$$

Indeed the unit source in (1) integrates to $`\int_s^r e^{-\int_u^r k}du`$ before dilation. Finiteness follows from the exponent greater than $1/2$.

This negative large-scale mass calculation has so far allowed unphysical sign changes in $Y$. The following step removes them and handles **all** competing stationary branches. For the same dilated profile let $`M_\lambda(c)`$ be the limiting expression (3) when $`Y_c(c)=0`$ for $c\ge\lambda s$. With $`w_\lambda(c)=\exp(-\int_c^\infty k_\lambda)`$, subtraction in (1) gives

$$
 M_\lambda(d)-M_\lambda(c)= w_\lambda(d)Y_c(d),\qquad
 M_\lambda'(c)=w_\lambda(c)(1-c^2 V(\phi_\lambda(c))).
$$

In particular $`M_\lambda(c)\to+\infty`$ as $c\to\infty$. Along any sequence of large integers $\lambda\to\infty$, choose a **single** regular value $`M_*`$ in $`(1,2)`$ for all these functions by the one-dimensional Sard theorem. Take the largest preimage $`c_\lambda`$ of $`M_*`$. It has positive derivative and $`Y_{c_\lambda}(r)>0`$ for every $`r>c_\lambda`$. These are genuine exteriors, with a simple minimal sphere, smooth upon reflection in proper distance and no outer minimal surface by the positive mean curvature of coordinate spheres. Their areas are at least $4\pi\lambda^2s^2$. This contradicts any finite largest stationary area at $`M_*`$, where Schwarzschild already supplies a stationary competitor. Choosing instead a common regular value in $`(-2,-1)`$ yields genuine negative-mass data by exactly the same argument. Thus either property in the question forces (5).

## 3. The test produces a global superpotential

Let $`S(z)`$ be the supremum of $`y(0)`$ in (4) at endpoint $z$. Under (5) it is finite everywhere. Indeed concatenation with any fixed finite path from $z$ to the vacuum carries the initial value to an affine function with strictly positive slope. This gives also a uniform bound on compact sets by using straight segments of unit duration. Arbitrarily short constant paths give $S\ge0$, arbitrarily long constant paths give $3S\ge -V$, and $`S(0)=1`$.

On a compact interval append a unit-speed segment of length $`|h|`$ from $z$ to $z+h$. This gives $`S(z+h)\ge S(z)-C|h|`$, and the reverse segment proves local Lipschitz continuity. At differentiability points concatenate a segment of velocity $v$ and duration $\tau$ and let $\tau\downarrow0$. The result, for all $v$, is

$$
 S'(z)v\ge -V(z)-3S(z)-v^2 S(z)/2 .
$$

Consequently $`|S'|^2\le 2S(V+3S)`$. The function $Q=\sqrt S$ is locally Lipschitz and $`|Q'|\le\sqrt{(V+3Q^2)/2}`$ almost everywhere. For instance use $\sqrt{S+\varepsilon}$ and the uniform derivative bound, then pass to the limit. At zero values of $Q$ its derivative vanishes almost everywhere on that set.

Continue $p$ outward on each ray from a small positive ray coordinate $`u_0`$ inside the test interval. The initial value dominates $Q$ by (5). Write

$$
 G(u,p)=\sqrt{(V(\pm u)+3p^2)_+/2}.
$$

Solve $`p'=G(u,p)+\varepsilon`$ with initial value increased by $\varepsilon$. Since $G$ is nondecreasing in nonnegative $p$, while the solution dominates $Q$ its difference from $Q$ has derivative at least $\varepsilon$ almost everywhere. Hence it continues to dominate. There is no finite-time blowup since $G$ has at most linear growth on compact $u$ intervals. Let $\varepsilon\downarrow0$ and take a diagonal compact-uniform limit by equicontinuity. It solves the unperturbed integral equation and dominates $Q$. As $3Q^2+V\ge0$, the positive-part cutoff is inactive. Both continuations match the derivatives of the germ and give a global $C^1$ superpotential $P$. This supplies the radial input needed in §4. This argument does not assume uniqueness at a zero of the square root.

## 4. Spherical area comparison

For completeness apply the completion of squares of [§3.3 of the weak-superpotential paper](https://arxiv.org/pdf/2611.21722) directly. On the exterior of the outermost sphere $`r_0`$, let $`D=r^3-r_0^3`$, $`w=e^{-\int_r^\infty k}`$. Then

$$
 \big[w\{r-r_0+DP^2-Y\}\big]'
 =w\left[2r^2\left(P_\phi+\frac{DP\phi_r}{2r^2}\right)^2+
 k\left(r-r_0+\frac{D r_0^3}{r^3}P^2\right)\right]\ge0.
$$

The bracketed primitive tends to zero at the inner endpoint, even if areal coordinates degenerate there, since $0\le w\le1$. At infinity its limit by (3) is $`M-r_0-r_0^3`$. For this spherical class this proves the Schwarzschild comparison and hence the requested stationary one. For regular-center data use $`r_0=0`$. Together with the fixed-mass construction and the global continuation this proves the equivalence.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
