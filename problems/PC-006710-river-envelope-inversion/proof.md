# The erosional clock, lost characteristics and minimal dating data

Take $`m,n>0`$, known $K$, upstream distance $s$, fixed drainage areas $`A(s)>0`$, prescribed base level zero and nonnegative slopes. Work on an outlet-rooted tree with a unique downstream path. Use the monotone Hamilton–Jacobi solution (entropy shocks in slope). Assume positive bounded rainfall and positive bounded uniform uplift, piecewise smooth. Below I specify the record window and distinguish continuous histories from finite resolution.

## An invariance at every exponent

Put $`x=\int_0^s A^{-m/n}ds`$, $d\theta=KP^m dt$ and $`R(\theta)=U/(KP^m)`$. Then

$$
z_\theta+z_x^n=R(\theta).
$$

Incompatible units of $x$ and $\theta$ cause no problem; $x/\theta$ has units of characteristic speed. Junctions inherit downstream elevation. All tributaries supply samples of the same equation. For any increasing change of calendar $\phi$ fixing the endpoints, replacing $`(U,P)`$ by $`(\phi' U\circ\phi,(\phi')^{1/m} P\circ\phi)`$ gives the very same final network. This holds also for a fixed spatial uplift multiplier. Different response times provide more clock coverage, not an absolute date. Unknown $K$ introduces a further rainfall-scale ambiguity.

## Exactly which clock data survive

Let $a$ be age measured backwards from the present in $\theta$ units, $`F(a)`$ the integral of $R$ over that recent interval. For $n\ne1$ put $`p=n/(n-1)`$, $`C=(n-1)n^{-p}`$ and $`L(v)=Cv^p`$ on $`v>0`$. Use infimum for $`n>1`$, supremum for $`0<n<1`$, denoting the operation by Opt. The profile in the outlet-controlled window is

$$
Z(x)=\operatorname{Opt}_{0<a\le H}\{F(a)+aL(x/a)\}.
$$

### Boundary value lemma and proof

On a path oriented upstream, prescribe continuous nondecreasing initial elevation $`Z_i`$ with $`Z_i(0)=0`$. In the uniform case the value is the stated outlet formula together with the initial candidates below, taking Opt over their union. Here $H$ is elapsed erosional time since that initial line, not an estimated age of the oldest point. The outlet-only formula holds at a sample if all initial candidates are dominated there. Use the continuous viscosity solution of $`Z_\theta+(Z_x)_+^n=R`$ with inflow trace zero and no upstream inflow. Equivalently in smooth-data regions take the entropy evolution of nonnegative slope with flux $q^n$. At jumps of the time forcing concatenate the continuous values. In the concave case in particular the supremum below is essential.

Indeed the convex dual of $q^n$ on positive slopes for $`n>1`$ is the maximum of $vq-q^n$, and the concave dual for $`n<1`$ is the minimum. Both give $L$. The corresponding dynamic programming principle adds the uplift integral and the travel action. It gives the equation by optimizing the last short segment (equivalently Hopf–Lax with sign reversal in the concave case). Jensen reduces each path of fixed duration to constant speed. Zero speeds use one-sided limiting values. Positive characteristics go upstream. If initial data $`Z_i`$ at age $H$ compete, include the additional candidates

$$
Z_i(y)+F(H)+HL((x-y)/H)
$$

for downstream $0\le y\le x$. Here are details on that solution selection. First cap the nonnegative path speed at $V$, setting $`L(0)=0`$ for $`n>1`$ and $`L(0)=-\infty`$ for $`n<1`$. Stop backwards on the initial line or on the first meeting of the outlet, where the boundary reward is zero. Cutting paths at an intermediate time and concatenating near optimizers proves dynamic programming. For interior tests the last short segment of duration $h$ gives the operator

$$
 \operatorname{Opt}_{0\le v\le V}\{Z(x-hv,\theta-h)+hL(v)+\int_{\theta-h}^\theta R\}.
$$

Jensen gives this equality even for variable speeds on that segment. At a local upper test, replacing the earlier value by the test function gives the subsolution inequality after subtracting the test value and dividing by $h$, and at a lower test it gives the supersolution inequality. The Hamiltonian is $`\sup(vq-L)`$ for the inf problem and $`\inf(vq-L)`$ for the sup problem. Negative slopes are unnecessary. For uniform forcing the formulas preserve monotonicity: in the sup case all candidates increase with $x$ and the initial interval expands. In the inf case transfer a candidate to a smaller $x$ by reducing the travel distance, replacing an initial foot above that point by the point itself. If a speed cap makes an outlet age unavailable at a larger $x$, this only deletes that inf candidate there. For the capped sup problem shift the initial foot right with $x$ if needed to maintain the speed cap. Thus every spatial test slope is nonnegative.

As $V$ increases, the explicit constant-speed candidate formulas converge monotonically to their uncapped values. For the inf case, ages tending to zero at fixed positive distance have diverging cost. In the sup case their reward tends to zero, while at zero travel distance for positive time the reward is minus infinity. The supremum allows zero as a limiting boundary reward. These observations and compactness of the remaining parameter intervals give continuity of the uncapped formula in the interior (one may approximate endpoints from inside). At initial time in the inf case finite-cost travel distances vanish, and in the sup case monotonicity of $`Z_i`$ bounds the value above by $`Z_i(x)+O(\theta)`$, with a lower test from a fixed positive speed. At the outlet the inf case uses a fixed positive speed as an upper test, while for the sup case all ages bounded away from zero have reward tending to minus infinity as $x\downarrow0$. This gives both traces. Equivalently extend the capped outlet calculations continuously into the interior away from any corner incompatibility. On compact interior rectangles the convergence is locally uniform by the monotone limit and continuity (for large caps the initial and outlet candidates join at the reachable front). The capped Hamiltonians converge uniformly on bounded nonnegative slopes to $q^n$, including $q=0$ where the concave error is $`-L(V)`$. Passing test extrema to the limit proves the viscosity assertion. Comparison for the continuous spatially homogeneous Hamiltonian follows by doubling the space and time variables with quadratic penalties and subtracting a positive time tilt from the subsolution: at a positive interior maximum the equal spatial test gradients cancel and the positive tilt contradicts the identical time source. Apply after subtracting the time primitive of $R$. One may first work on the half-line with bounded uniformly continuous extensions of the initial data, then restrict by the path formula. For localization use a small growing penalty and pass its coefficient to zero at fixed doubling scale before sending that scale to zero.

For a point $v$ in a tree, use **its own** downstream path $`\pi_v`$, parametrized by cumulative $\chi$ from its outlet. Write the prescribed multiplier on it as $`b_{\pi_v}(x)`$. The cost from time $\sigma$ to $\theta$ is

$$
 Z_{\rm start}+\int_\sigma^\theta
 [L(\dot X(s))+b_{\pi_v}(X(s))R(s)]\,ds,\qquad X(\theta)=x_v,\quad\dot X\ge0 .
$$

Start at the outlet with value zero or at a point on the initial line with its actual initial value. At a fork the trace on each outgoing edge equals the incoming value at the arrival time. Splitting at that time proves the path rule recursively. There is no minimization over sibling tributaries. For bounded continuous path multipliers the bounded-speed argument uses an $`o(h)`$ last-step source error, and no constant-speed reduction is made for the entire path. Use this rule on the nonnegative-slope branch, checking that the resulting profile remains nondecreasing through the history. A nondecreasing positive multiplier along each path suffices by translating paths upstream, truncating at the outlet when comparing infima, or translating the initial foot in the supremum comparison (for an outlet start one may instead traverse the extra distance by increasing the speed in the concave case). If a prescribed pattern drives the model outside the assumed slope class, an additional rule for adverse slopes is needed. For uniform forcing all branches, where outlet controlled, give only more samples or a longer span of the **same** curve. Patterned branches can supply different linear tests but preserve the common time warp. Unknown initial topography is a nuisance function: take the union over admissible initial profiles, retaining the junction constraints.

Here is an equivalence test independent of hidden footpoint assignments. For $`n>1`$ form

$$
F_{\rm env}(a)=\sup_{x\ {\rm observed}}[Z(x)-aL(x/a)].
$$

For $`n<1`$ use infimum. Every feasible $F$ lies above this envelope for $`n>1`$, below it for $`n<1`$. Conversely this inequality **and contact for every observed point** are sufficient and necessary. Contact means that for each $x$ at least one candidate realizes $`Z(x)`$; limiting contact suffices for unattained extrema. Include the initial candidates as additional inequalities and possible contacts when needed. This follows by applying Opt to all inequalities. For patterned uplift the corresponding conditions are linear inequalities on path integrals of $R$, with contact at every output point. These characterize the entire equivalence class, so a functional is identified exactly if constant on that class. In particular the envelope and active intercepts are identified, not an arbitrary noncontact interpolation.

On a smooth exposed segment with positive slope $`q=Z'(x)`$ the active age and cumulative uplift follow directly:

$$
a=\frac{x}{n q^{n-1}},\qquad F(a)=Z(x)-aL(x/a).
$$

This uses differentiation at an optimizer; distinct ages yield distinct slopes. At an interior stationary age $`R_{\rm past}(a)=F'(a)=q^n`$. A kink can skip an age interval, and a fan can expose just one age over many locations. For example with $n=2$, $F=4a$ through age one and $F=a+3$ afterwards, the candidates $2x$ and $x+3$ cross at $x=3$ with valid ages $3/4$ and $3/2$. Raising $F$ slightly inside that skipped interval by a smooth compact bump preserving monotonicity changes no profile. Even a perfectly known rainfall history cannot recover the erased detail. For $n=1$ the sole speed is one and $`Z(x)=F(x)`$ in the outlet window.

## Minimal information at a chosen resolution

On fully exposed ages the missing independent function is the increasing age-to-calendar map $`t_b(a)`$, expressed as positive lookback time. Then $`P=(1/(K t_b'))^{1/m}`$ and $`U=F'/t_b'`$. A continuously dated sequence of identifiable markers suffices. Any open interval between finitely many dates admits nonidentity smooth time warps fixing every date. No finite list of marker dates identifies unrestricted histories.

For $J$ exposed age bins with known edges, exact targets can instead be the bin averages of $U$ and $P^m$. For each bin they are $`\Delta F/\Delta t_b`$ and $`\Delta a/(K\Delta t_b)`$. The $J$ durations are freely variable and sufficient, requiring $J$ independent regular scalar constraints, or $J-1$ if the total span is known. This dimension lower bound follows already on positive piecewise-constant forcings by invariance of dimension. Dates of independently correlated terraces at bin edges work. A measured rainfall integral or uplift rate works only if it fixes the duration in question. In a genuinely hidden block with fixed endpoint values of $F$, one needs in addition its missing interior cumulative uplift values, or equivalent independent data, one per freely variable knot. Small bumps on strict slack demonstrate necessity. This count assumes identifiable age edges and no further parametric priors.

Resolution cannot exceed exposed age sampling and dating resolution. To first order $`\delta a/a=\delta x/x-(n-1)\delta q/q`$. Map those uncertainties through $`t_b'`$ and include calendar errors at both edges before differencing. Near shocks use separate one-sided bounds. No calendar resolution in years can be assigned without such information. A changing drainage area can break the clock symmetry only if known in calendar time and not just a common unknown separable factor.

## What different observations actually determine

Take the exposed uniform solution with known initial line or demonstrated outlet control. Write $`a(t)`$ for erosional lookback at calendar lookback $t$, and $`w_r`$ for a normalized catchment weighting over sampled channels. A discharge-corrected spatial profile supplies $`q(x,a)`$ by forward propagation for a candidate history at clock age $a$. Then the erosion **integral** for a dated window $`[t_1,t_2]`$ is

$$
 Y_r=\int_{a(t_1)}^{a(t_2)} B_r(a)\,da,\qquad B_r(a)=\int q(x,a)^n\,dw_r(x).
$$

This assumes fixed spatial weighting and that the instrument measures channel incision or has a known sediment-routing conversion. Supply an explicit routing kernel if it measures a delayed catchment export. For known clock profile a cumulative observation from today with $`B_r>0`$ determines its far endpoint by one increasing inverse. A window with both endpoints unknown gives only a difference of primitives. Densely known instantaneous rates $`y_r(t)`$ yield $`a'=y_r/B_r(a)`$ and hence both histories on exposed intervals. If the clock evolution itself depends on hidden values of $F$, compute the integral for each candidate, without treating $`B_r`$ as known.

A terrace date is an anchor only after its formation event has been correlated to a specific clock age. A strath elevation alone need not provide this correspondence. For thermochronology specify a forward response, for example a linearized known transfer kernel $`K_i(t)`$ for exhumation at a point with incision factor $`B_i(a)`$. The data constrain

$$
 Y_i=\int K_i(t_b(a)) B_i(a)\,da.
$$

With a thermal forward model this expression is replaced by its actual observation operator, including burial and geothermal parameters. A flat kernel on a complete clock window fixes no timing within it. In a piecewise linear calendar with knot basis $`\phi_j(a)`$ the sensitivity to free time knots is $`\int K_i'(t_b(a))\phi_j(a)B_i(a)\,da`$ with fixed endpoints. For a linear response in the unknowns this matrix gives the precise nullspace. In the nonlinear case full column rank suffices for local recovery by an invertible minor, and global recovery requires injectivity on the feasible set. Singular Jacobians alone do not prove nonuniqueness. For example affine-in-time kernels and known independent spatial weights can give linear full-rank tests, while proportional rows recover only one combination. No generic number of cooling ages can substitute for specifying the kernels.

Known changing area modifies the clock equation in a reference coordinate based on $`A_0`$ to
$`Z_\theta+[A(x,t_b)/A_0(x)]^m Z_x^n=bR`$.
Thus a separable $`A=A_0(x)c(t)`$ merely replaces rainfall by $Pc$ and leaves a full reparametrization ambiguity even if $c$ is known. With genuine space-time variation evaluate the action by replacing $`L(v)`$ by $`D L(v/D)`$ for $`D=(A/A_0)^m`$ on each path, including the candidate calendar. A time warp preserving all spatial ratios $`A(x,t)/A(y,t)`$ can be absorbed by rainfall normalization. Injective time signatures remove this particular symmetry but do not by themselves prove inversion of a single present profile. For any such records the exact test is intersection of the path inequalities and contacts with all observation level sets and comparison of the target functions over that intersection. This includes shared unknown initial data and is not a count of observables alone.

For a constructive finite-resolution example use $n=2$ with the skipped interval above. Perturbing $F$ by a small nonnegative bump in a strict interior gap preserves the present profile and the full calendar. Therefore even a calendar known continuously cannot determine that uplift detail. In a block with $J$ unknown positive durations and $k$ independent interior slack uplift knots, $J+k$ independent scalar data suffice by giving all durations and the missing $F$ values. One fewer is needed with a fixed total duration. They are necessary on an open set of these parameters for continuous observations by invariance of dimension. At non-strict contacts count only free parameters. Knowing erosion during a dated interval and the elevation change at its endpoints fixes its uplift integral by integrating the incision equation, supplying just such a missing increment. Disconnected or unexposed ages need their own constraints.

For a dated cumulative erosion endpoint with $`B_r\ge b_*>0`$, error $e$ in the integral gives age error at most $`e/b_*`$ for fixed $`B_r`$. For two recovered calendar knots with errors $`e_i,e_{i+1}`$ a guaranteed ordered bin requires duration larger than their sum. With exact numerator $Q$ and duration $T$ the mean-rate error is at most $`|Q|(e_i+e_{i+1})/[T(T-e_i-e_{i+1})]`$. For linear measurements with noise norm $\delta$ the least-squares knot error is bounded by $`\delta/\sigma_{\min}`$ on a full-column-rank design. This makes the attainable temporal resolution depend explicitly on dating density, spatial sampling, signal and kernel conditioning.

[Royden and Perron (2013)](https://doi.org/10.1002/jgrf.20031) describe slope-patch information loss at migrating knickpoints. [Goren (2016)](https://doi.org/10.1002/2016GL070451) develops a time-dependent climatic and tectonic response and inversion framework. The contribution here is the contact characterization including inactive ages, together with data sufficiency and lower bounds for joint recovery at a specified resolution.

## Sharp inversion with interval data

The contact description has a constructive version which returns exact ranges without estimating slopes from noisy data. Fix a horizon $H$, uniform uplift and the initial profile on each path (or restrict to demonstrated outlet control). In this section allow absolutely continuous $F$ with known rate bounds $`0<r_-\le F'\le r_+<\infty`$ almost everywhere. These are additional priors for computing uncertainty intervals. The value formula extends to these histories by approximation of the time forcing in $L^1$, since changing its primitive uniformly by $\delta$ changes each candidate by at most $\delta$.

Use $\sigma=1$ for $`n>1`$ and $-1$ for $`n<1`$. Put $G=\sigma F$ with $\alpha\le G'\le\beta$ using the sorted signed bounds. At each observation $i$ sort the signed data endpoints into $`l_i,u_i`$. The forward test becomes

$$
l_i\le \min_{s\in[0,H]}(G(s)+c_i(s))\le u_i.
$$

For $`0<s<H`$, $`c_i(s)=\sigma sL(x_i/s)`$. At $H$ take the minimum over the signed outlet and initial costs, excluding the common $`G(H)`$. Include the age-zero limiting cost ($`+\infty`$ in the convex case and zero in the signed concave case at $`x_i>0`$). Omit the known outlet $`x_i=0`$ after checking its datum. These extended costs are lower semicontinuous, so the minima are attained. The formulas also apply to a finite candidate list in a discretized inverse problem. Treat that list as its own model.

Let $\mathcal D$ be a list of direct constraints $`d_j\le G(t_j)\le e_j`$ including $`G(0)=0`$. Define the propagation cone $`k(h)=\min(\alpha h,\beta h)`$, the minimum change on displacement $h$. Form

$$
 G_0(t)=\max\left\{\sup_j[d_j+k(t-t_j)],
       \sup_{i,s}[l_i-c_i(s)+k(t-s)]\right\}.
$$

Check the upper direct constraints and the upper sample tests on $`G_0`$. These tests are necessary and sufficient for feasibility. Indeed the cone inequality $`G(t)\ge G(s)+k(t-s)`$ is equivalent to the derivative box for absolutely continuous functions. Supremizing translates preserves the inequality, since $`k(h+h')\ge k(h)+k(h')`$. Thus $`G_0`$ meets all lower bounds and is the least such function. If it fails any upper test, increasing it cannot help.

For feasible data set $`C_i=\{s:G_0(s)+c_i(s)\le u_i\}`$. The sharp attainable upper endpoint at an age $t$ is

$$
 G_*(t)=\min\left\{\inf_j[e_j-k(t_j-t)],
   \inf_i\max_{s\in C_i}[u_i-c_i(s)-k(s-t)]\right\}.
$$

To see this, require $`G(t)\ge v`$. The least candidate is now
$`G_v(s)=\max(G_0(s),v+k(s-t))`$. A sample still admits a witness precisely when some $`s\in C_i`$ satisfies $`v\le u_i-c_i(s)-k(s-t)`$. Compactness and upper semicontinuity give attainment. Different samples may choose different witnesses of the same function. Direct bounds give the first term. Thus **every** value in $`[G_0(t),G_*(t)]`$ occurs, with explicit witness $`G_v`$. The pointwise upper endpoint need not be jointly feasible as a curve. The identified cumulative ages are precisely those with zero interval width.

For two ages $`x<y`$ write $h=y-x$. Even the bin increment has an exact interval:

$$
 \max\{\alpha h,G_0(y)-G_*(x)\}
 \ \le G(y)-G(x)\le\
 \min\{\beta h,G_*(y)-G_0(x)\}.
$$

For the upper extreme keep the value at $x$ minimal and raise the lower bound at $y$ to $`\min(G_*(y),G_0(x)+\beta h)`$. Its added cone does not raise $x$. For the lower extreme keep $y$ minimal and raise $x$ to $`\min(G_*(x),G_0(y)-\alpha h)`$. Vary each bound continuously from its minimum to obtain all intermediate increments. Undo the sign, sorting endpoints when needed. Given a dated duration, division gives sharp bounds on mean uplift. These results require no choice of active characteristic at a shock. For an unknown horizon or initial profile take the union of the resulting feasible sets, which need not be an interval. For spatially patterned uplift the earlier path characterization still applies, but the scalar cone argument need not.

**Examples in continuous time.** Take $H=2$, $1\le F'\le3$, and the outlet-controlled problem. For $n=2$, $x=2$ and exact datum $Z=2$, the minimum of $s+1/s$ is attained only at one. Necessarily $`F(1)=1`$. The entire first unit interval is fixed, whereas $`F(2)`$ ranges from 2 to 4. The extremizers are linear after age one with slopes 1 and 3. For $n=1/2$, $x=1/2$ and exact datum $Z=1/2$, the reward $`F(s)-s^2/2`$ forces $`F(1)=1`$ as well. At age two the feasible range is now $`[2,5/2]`$. The upper value is realized by $`F(s)=(1+s^2)/2`$ after one. Thus even the same rate prior and the same first pinned age can give different identifiable increments on the two branches.
