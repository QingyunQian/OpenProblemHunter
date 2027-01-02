# A thermal probe cost for rotating thermofield states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result and regime

I use the state-preparation option and the volume option of PC-9209. My elementary operations include Euclidean filters. The theory is a strongly coupled two-dimensional CFT with a classical Einstein dual. Work per unit spatial length, taking the infinite-line limit first. The thermofield double evolves in a fixed rotating frame. Subtract the costs at zero evolution time, keeping the regulator and all couplings identical. Write $S$ for the thermal entropy of *one* side, in the same spatial box as the extensive costs.

For the prescription below the exact boundary answer in this limit is
$$
\frac{C(t)-C(0)}{4S}=\log\cosh x,\qquad x=\pi |t|/\beta .
$$
For the classical rotating BTZ solution put $\eta=(r_+^2-r_-^2)/(2r_+^2)$ and $q=\sqrt{1-\eta}$. I obtain the global estimate
$$
0\le \frac{V_{\max}(t)-V_{\max}(0)}{4S G_N L}-\log\cosh x
\le q\log\cosh(x/q)-\log\cosh x\le (1-q)\log 2 .
\tag{1}
$$
Thus there is a match in the classical near-extremal scaling limit, including times of order $\beta$. Take large central charge before sending the ratio of cold to hot chiral temperatures to zero, keeping the hot temperature finite. The bound is uniform in classical time. This statement about the classical answer does not commute finite-entropy recurrence limits with large central charge. For nonzero $\eta$ and $x>0$ the first inequality is strict. The failure away from the limit provides a check on the specificity of the prescription.

## Boundary rule, fixed before any endpoint is specified

Choose a bath inverse temperature $\beta$ and a boundary clock $H-\Omega J$ with $|\Omega L|<1$ on the line with metric $-dt^2+L^2d\phi^2$. Here $J$ generates displacement in $\phi$. Fix $K=\beta(H-\Omega J)$, a nonidentity local primary $O$ of dimension $\Delta>0$, and positive regulator $\epsilon$. The scale $S$ is the Gibbs entropy of this clock at unit dimensionless inverse temperature, computed from $\operatorname{Tr}e^{-K}$. A common factor of four fixes CV units throughout.

Regulate first in a box with a spectral cutoff. Use the normalized vectorized identity as reference in two conjugate copies. Allow arbitrary piecewise smooth concatenations of normalized left filters and evolutions
$$
|\psi\rangle\ \longmapsto\
e^{-K\,dz}|\psi\rangle/\|e^{-K\,dz}|\psi\rangle\|,\quad
z=s+iu,\quad 0\le s\le\tfrac12 ,
$$
starting at $z=0$. Both signs of the real and imaginary increments are allowed within the strip. The inverse filters are well-defined on the regulated space. The strip allocates a fixed thermal preparation budget between zero filtering and a full half-density. Operations have the usual normalized imaginary-time interpretation for the real increment, with no charge for postselection probabilities beyond the metric below. This defines a restricted preparation complexity, with infinite cost off the reachable set.

Calibrate an increment by how far that **same conjugation** moves a probe in Hilbert–Schmidt projective space. The vector to use is
$$
X(z)=e^{-(\epsilon+z)K}O\,e^{-(1/2+\epsilon-z)K}.
$$
It starts with the indicated fixed split and obeys $dX=-[K,X]\,dz$. The cost is
$$
dC=\frac{4S}{\sqrt{2\Delta}}
\left(\frac{\|dX\|^2}{\|X\|^2}
-\frac{|\operatorname{Tr}X^\dagger dX|^2}{\|X\|^4}\right)^{1/2}.
\tag{2}
$$
Equivalently, it charges the standard deviation of transition energies $K_i-K_j$ under the normalized weights $|X_{ij}|^2$, times $|dz|$ and the stated constant. It is positive for a probe with at least two transition frequencies. The clock, primary and infinitesimal cost are fixed on the entire strip. No final-time information enters. The accumulated real coordinate is identifiable from the Schmidt weights for a nonscalar clock. A probe kept as a calibration device need not itself be prepared as part of the target.

At finite regulator this is a matrix prescription irrespective of the coupling. For the continuum metric remove the spectral cutoff at fixed $\epsilon$ and take the long-line limit for the probe correlator and entropy density. The reference can equivalently be retained as a regulated boundary condition at $s=0$. A finite cutoff calculation uses the same cutoff for all endpoints. With the probe insertions separately smeared by $\epsilon$, thermal trace derivatives converge on the closed strip. In the line limit one can use directly the thermal correlator and spectral definition of the metric. The calibrator is independent of the vector being prepared.

### Optimization

We now ask for the family obtained by evolving the standard purification of $e^{-K}$ for time $t$ on one side. This requires $s=1/2$ and $u=t/\beta$. Products of the elementary operations commute up to normalization. Any alternative imaginary endpoint must give equal phases on all energy differences. One may choose a generic noncommensurate rotating clock in the box, or use the continuous spectrum of the line. For onsets of a possible periodic identification take the shortest representative. There is no nonzero period on the line. Every admissible path to this endpoint prepares the target.

Put $b=1+4\epsilon$. The squared norm of $X$, divided by the partition function at $bK$, is a thermal two-point function with separation $2(\epsilon+s)$ in units of the clock. Mapping the infinite thermal cylinder to the plane gives
$$
\|X\|^2=\mathrm{const}\,\left[\sin\frac{2\pi(\epsilon+s)}{b}\right]^{-2\Delta}.
$$
Indeed the two chiral inverse temperatures are proportional to $b\beta(1\pm\Omega L)$ and each separation contains the same chiral factor. Both sine arguments therefore agree. This uses the infinite-line thermal state and a primary, with both chiral weights included. See the Lorentzian form in [Eq. (3.2)](https://arxiv.org/pdf/1001.3208#page=6).

The projective metric of a holomorphic lift is $\partial_z\partial_{\bar z}\log\|X\|^2\,|dz|^2$. With $\theta=2\pi(\epsilon+s)/b$, $w=2\pi u/b$, its line element squared becomes
$$
\frac{\Delta}{2}\frac{d\theta^2+dw^2}{\sin^2\theta}.
$$
The strip $\delta\le\theta\le\pi-\delta$, $\delta=2\pi\epsilon/b$, maps by $\exp(w+i\theta)$ to the region at bounded hyperbolic distance from the vertical geodesic. It is geodesically convex (distance to a geodesic is convex along geodesics in the hyperbolic plane). Consequently the ambient geodesic gives both a lower bound on *every* circuit and an admissible minimizer. The upper-half-plane distance formula between opposite edges yields
$$
C_\epsilon(t)=4S\,\operatorname{arcosh}
\frac{\cosh(x/b)}{\sin\delta}.
$$
Subtract $C_\epsilon(0)$, then take $\epsilon\downarrow0$. This proves the boundary formula including small times. Rescaling $O$ does nothing and the dimension factor cancels. The logarithm comes from optimizing the probe length. It was not a step price.

## Independent bulk calculation

In the exterior the rotating metric is
$$
ds^2=-f\,dt^2+dr^2/f+r^2(d\phi-r_+r_-dt/(Lr^2))^2,\quad
f=\frac{(r^2-r_+^2)(r^2-r_-^2)}{L^2r^2}.
$$
Here $\Omega=r_-/(Lr_+)$, $\kappa=2\pi/\beta=(r_+^2-r_-^2)/(L^2r_+)$.
For coordinate length $B$ the CFT thermal entropy $\pi cBL(\beta_+^{-1}+\beta_-^{-1})/6$ with $\beta_\pm=\beta(1\pm\Omega L)$ and $c=3L/(2G_N)$ gives $S=Br_+/(4G_N)$. The angular shift in the boundary evolution preserves the entire anchor. By stationarity one can put future times $t/2$ on each side.

### Why the angular reduction gives the maximum

Use a large periodic box for the translational direction and cut off both ends at equal radius. Use the usual achronal two-sided Cauchy slices in the outer Kruskal block, with no winding into another extension. The following reduction avoids assuming that a maximizing slice inherits the Killing symmetry.

In base Kruskal coordinates write the metric as
$$
F(T,X)(-dT^2+dX^2)+r^2(d\phi+A(T,X)dX)^2 .
$$
The connection's $dT$ component has been gauged away by integrating it at fixed $X$, which merely shifts the angular labels at each endpoint. $F>0$. A Cauchy slice is a graph $T=h(X,\phi)$ since the $T$ lines are timelike. Its density is
$$
W(h,X)\sqrt{1-(h_X-Ah_\phi)^2-F h_\phi^2/r^2},
\qquad W=r\sqrt F .
$$
Write $v=h_X-Ah_\phi$. Drop the last nonpositive term under the square root. At fixed $X$, sort $h$ over uniform $\phi$ into its nondecreasing quantile $Q(X,p)$, $0<p<1$. These curves retain the anchor values. Smooth compact graphs give Lipschitz quantiles in $X$ because sorting contracts the sup norm. For every smooth test function $g$,
$$
\int_0^1 g'(Q)Q_X\,dp
=\partial_X\langle g(h)\rangle_\phi
=\langle g'(h)v\rangle_\phi .
$$
The connection term integrates to zero as an angular total derivative. For almost every $X$, $Q_X$ is constant almost everywhere on each flat interval of the quantile. Indeed for a pair of ranks their ordered difference has derivative zero wherever it vanishes and both derivatives exist. Apply Fubini to pairs. Thus $Q_X$ represents the conditional mean of $v$ at fixed height, including atoms. In particular $|Q_X|\le1$. Conditional Jensen for the concave function $\sqrt{1-v^2}$ bounds the volume per coordinate length by
$$
\int_0^1dp\int W(Q,X)\sqrt{1-Q_X^2}\,dX .
$$
Each integrand in rank is now an admissible one-dimensional length. Conversely any single such profile can be used at all angles. This establishes equality of the suprema.

For clarity, the base problem is ordinary timelike length in the auxiliary metric $W^2(dX^2-dT^2)$ with the negative-sign convention reversed if necessary, $X$ future. The finite-anchor causal diamond is compact. The exterior cutoff cannot be exceeded by such curves since $X^2-T^2$ increases towards each exterior endpoint there. The inner horizon is at infinite outer Kruskal product. The anchors are timelike related in this auxiliary metric. A maximum exists by compactness of the 1-Lipschitz graphs and upper semicontinuity of concave length, and is a timelike geodesic by local length maximization in normal neighborhoods. It lifts to a smooth spacelike invariant slice. This also explains why null pieces in the sorted upper bound do not enlarge the optimum.

### Time, momentum and a uniform error bound

The reduced functional per coordinate length is $\int r\sqrt{dr^2/f-fdt^2}$. Denote its positive endpoint momentum for increasing time by $P$. Put
$$
D=(r_+^2-r_-^2)/2,\quad m=(r_+^2+r_-^2)/2,\quad
y=(r^2-m)/D,\quad a=LP/D,\quad s_*=\sqrt{1-a^2}.
$$
The first integral on the right branch is $dt/dr=-P/[f\sqrt{P^2+r^2 f}]$. The first turning point from infinity solves $P^2+r^2 f=0$ at $y=s_*$. A returning geodesic has $0\le a<1$ since the double root takes infinite length to reach and larger momentum cannot turn. The other half has the same duration up to the common Killing shift. Matching through the horizons in regular coordinates gives the real principal value of the Schwarzschild-time integral (the two logarithmic divergences cancel). With $R(y)=r/r_+=\sqrt{1+\eta(y-1)}$,
$$
x=-a\,\mathrm{PV}\int_{s_*}^{\infty}
\frac{R(y)\,dy}{(y^2-1)\sqrt{y^2-s_*^2}}
=\operatorname{atanh}a-\eta a\,J(a),
$$
$$
J(a)=\int_0^\infty\frac{dv}{(1+y)(1+R(y))},\qquad y=s_*\cosh v .
$$
The second form splits off $R=1$ and uses $(R-1)/(y-1)=\eta/(R+1)$. For the principal term $u=\tanh v$ gives the elementary integral of $1/(u^2-a^2)$. A finite radial cutoff truncates the first integral at $Y$ and adds a positive tail to $x$, vanishing as $Y\to\infty$.

Now $J_0=\int_0^\infty dv/(1+y)=\operatorname{atanh}(a)/a$ by the half-angle substitution. Since $R\ge q$,
$$
q\,\operatorname{atanh}a\le x\le\operatorname{atanh}a .
$$
The branch is unique. For $g=1/[(1+y)(1+R)]$,
$$
-(1+y)^2 g'=\frac1{1+R}+\frac{\eta(1+y)}{2R(1+R)^2}
\le\frac{3}{2(1+q)}
$$
because $\eta\le1/2$ implies $\eta(1+y)\le R^2$. Since $y$ decreases with $a$ at fixed $v$, $(aJ)'\le3(aJ_0)'/[2(1+q)]$. Hence $dx/da\ge[1-3(1-q)/2]/(1-a^2)>0$. The cutoff tail is also increasing since $a/\sqrt{y^2-1+a^2}$ increases for $y>1$. This justifies the continuous maximizing branch including the cutoff removal for fixed $x$.

The first variation at the two anchors, each moved by $dt/2$, gives $dV_{\max}/dt=BP$. With $x=\kappa t/2$ this becomes
$$
\frac{d}{dx}\frac{V_{\max}(t)-V_{\max}(0)}{4S G_N L}=a .
$$
One may first integrate at common cutoff and use bounded convergence since $a\le1$. The inequalities $\tanh x\le a\le\tanh(x/q)$ give (1) by integration. The upper difference increases to $(1-q)\log 2$. Time reflection together with angular reflection handles negative $t$.

## Scope and checks

[The independent quadrature](../btz.py) checks the volume integral directly against (1). The matched-cutoff integrand for the dimensionless difference is $R(y_s)/y_s-R(y_1)/y_1$ in $z$, where $y_s=\sqrt{z^2+s_*^2}$ and $y_1=\sqrt{z^2+1}$. The vanishing upper-end mismatch comes from imposing a common $y$ cutoff before sending it to infinity. Rationalizing and substituting $z=\sinh v$ gives the code. It also checks the Hamilton–Jacobi derivative. The analytic bound is independent of the numerical tests.

The [rotating BTZ problem](https://arxiv.org/abs/2108.09281) and [geometric complexity in CFT](https://arxiv.org/abs/2005.02415) have substantial prior literature. [Challenge 6268](https://github.com/OpenRSI-Foundation/physics-commons/issues/6268) rules out interpreting an assigned target price as a solution. Equation (2) is instead a fixed local transition-energy variance on controls. The [source-weight result](https://github.com/OpenRSI-Foundation/physics-commons/issues/20959) addresses a different geometry. The match does not select a unique definition of complexity or exclude [other bulk diagnostics](https://arxiv.org/abs/2111.02429). I make no claim about CA, a universal unitary gate set, or equality of absolute formation constants. The comparison is the finite difference of two separately minimized preparations and of two separately maximized volumes.
