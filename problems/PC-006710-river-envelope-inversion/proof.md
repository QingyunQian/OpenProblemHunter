# The erosional clock, lost characteristics and minimal dating data

Take $m,n>0$, known $K$, upstream distance $s$, fixed drainage areas $A(s)>0$, prescribed base level zero and nonnegative slopes. Work on an outlet-rooted tree with a unique downstream path. Use the monotone Hamilton–Jacobi solution (entropy shocks in slope). Assume positive bounded rainfall and positive bounded uniform uplift, piecewise smooth. Below I specify the record window and distinguish continuous histories from finite resolution.

## An invariance at every exponent

Put $x=\int_0^s A^{-m/n}ds$, $d\theta=KP^m dt$ and $R(\theta)=U/(KP^m)$. Then
$$z_\theta+z_x^n=R(\theta).$$
Incompatible units of $x$ and $\theta$ cause no problem; $x/\theta$ has units of characteristic speed. Junctions inherit downstream elevation. All tributaries supply samples of the same equation. For any increasing change of calendar $\phi$ fixing the endpoints, replacing $(U,P)$ by $(\phi' U\circ\phi,(\phi')^{1/m} P\circ\phi)$ gives the very same final network. This holds also for a fixed spatial uplift multiplier. Different response times provide more clock coverage, not an absolute date. Unknown $K$ introduces a further rainfall-scale ambiguity.

## Exactly which clock data survive

Let $a$ be age measured backwards from the present in $\theta$ units, $F(a)$ the integral of $R$ over that recent interval. For $n\ne1$ put $p=n/(n-1)$, $C=(n-1)n^{-p}$ and $L(v)=Cv^p$ on $v>0$. Use infimum for $n>1$, supremum for $0<n<1$, denoting the operation by Opt. The profile in the outlet-controlled window is
$$Z(x)=\operatorname{Opt}_{0<a\le H}\{F(a)+aL(x/a)\}.$$
Indeed the convex dual of $q^n$ on positive slopes for $n>1$ is the maximum of $vq-q^n$, and the concave dual for $n<1$ is the minimum. Both give $L$. The corresponding dynamic programming principle adds the uplift integral and the travel action. It gives the equation by optimizing the last short segment (equivalently Hopf–Lax with sign reversal in the concave case). Jensen reduces each path of fixed duration to constant speed. Zero speeds use one-sided limiting values. Positive characteristics go upstream. If initial data $Z_i$ at age $H$ compete, include the additional candidates
$$Z_i(y)+F(H)+HL((x-y)/H)$$
for downstream $0\le y\le x$. For a fixed spatial multiplier $b(x)$ use the same Opt over monotone paths but integrate $L(\dot x)+b(x)R(\theta)$ along the path from initial line or outlet. The short-segment argument is unchanged. Unknown earlier topography cannot be assumed to provide a date.

Here is an equivalence test independent of hidden footpoint assignments. For $n>1$ form
$$F_{\rm env}(a)=\sup_{x\ {\rm observed}}[Z(x)-aL(x/a)].$$
For $n<1$ use infimum. Every feasible $F$ lies above this envelope for $n>1$, below it for $n<1$. Conversely this inequality **and contact for every observed point** are sufficient and necessary. Contact means that for each $x$ at least one candidate realizes $Z(x)$; limiting contact suffices for unattained extrema. Include the initial candidates as additional inequalities and possible contacts when needed. This follows by applying Opt to all inequalities. For patterned uplift the corresponding conditions are linear inequalities on path integrals of $R$, with contact at every output point. These characterize the entire equivalence class, so a functional is identified exactly if constant on that class. In particular the envelope and active intercepts are identified, not an arbitrary noncontact interpolation.

On a smooth exposed segment with positive slope $q=Z'(x)$ the active age and cumulative uplift follow directly:
$$a=\frac{x}{n q^{n-1}},\qquad F(a)=Z(x)-aL(x/a).$$
This uses differentiation at an optimizer; distinct ages yield distinct slopes. At an interior stationary age $R_{\rm past}(a)=F'(a)=q^n$. A kink can skip an age interval, and a fan can expose just one age over many locations. For example with $n=2$, $F=4a$ through age one and $F=a+3$ afterwards, the two minima at $x=6$ are $a=3/2$ for the first formula **if extended** and $a=3$ for the second. To locate the actual shock one must respect the branch domains: the candidates $2x$ and $x+3$ cross at $x=3$ with valid ages $3/4$ and $3/2$. Raising $F$ slightly inside that skipped interval by a smooth compact bump preserving monotonicity changes no profile. Even a perfectly known rainfall history cannot recover the erased detail. For $n=1$ the sole speed is one and $Z(x)=F(x)$ in the outlet window.

## Minimal information at a chosen resolution

On fully exposed ages the missing independent function is the increasing age-to-calendar map $t_b(a)$, expressed as positive lookback time. Then $P=(1/(K t_b'))^{1/m}$ and $U=F'/t_b'$. A continuously dated sequence of identifiable markers suffices. Any open interval between finitely many dates admits nonidentity smooth time warps fixing every date. No finite list of marker dates identifies unrestricted histories.

For $J$ exposed age bins with known edges, exact targets can instead be the bin averages of $U$ and $P^m$. For each bin they are $\Delta F/\Delta t_b$ and $\Delta a/(K\Delta t_b)$. The $J$ durations are freely variable and sufficient, requiring $J$ independent regular scalar constraints, or $J-1$ if the total span is known. This dimension lower bound follows already on positive piecewise-constant forcings by invariance of dimension. Dates of independently correlated terraces at bin edges work. A measured rainfall integral or uplift rate works only if it fixes the duration in question. In a genuinely hidden block with fixed endpoint values of $F$, one needs in addition its missing interior cumulative uplift values, or equivalent independent data, one per freely variable knot. Small bumps on strict slack demonstrate necessity. This count assumes identifiable age edges and no further parametric priors.

Resolution cannot exceed exposed age sampling and dating resolution. To first order $\delta a/a=\delta x/x-(n-1)\delta q/q$. Map those uncertainties through $t_b'$ and include calendar errors at both edges before differencing. Near shocks use separate one-sided bounds. No calendar resolution in years can be assigned without such information. A changing drainage area can break the clock symmetry only if known in calendar time and not just a common unknown separable factor.
