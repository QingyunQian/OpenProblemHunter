# A transfer law with two projected poles and a resolved inner scattering region

**Answer.** The central law is a mixture of arcsine laws. Its intermediate wings have density proportional to the inverse **third** power of the energy change. The coefficient, turnover scales and sign dependence can all be predicted. The parameter controlling the turnover is proportional to the product of mass ratio and speed ratio. A two-body deflection regularizes the impulse pole. Quadratic recoil and rejection can become important even before that regularization. I give the exact finite-parameter law by a scattering quadrature, the analytic fast-light limit and an inner approximation, with direct integrations that test where these approximations hold. No exact Student law is assumed.

![Exceedance, conditional second moment and fits in five regimes](flyby.svg)

[Disk quadrature and the second-order wing](disk.md) derive the next term from the two projected poles, including near coincidences. [Second moment and disruption](moments.md) gives the finite matching constant and tests this prediction in five regimes.

## 1. Scattering quadrature

Set $`V=\sqrt{GM/a}`$ and use units $`M,a,V`$ for mass, length and speed. Write

```math
U=v/V,\quad \eta=m/M,\quad B_*^2=1+2/U^2,\quad
 e=\frac{\Delta E}{MV^2/4},\quad c=2\eta/U,\quad X=e/c.
```

The initial binary energy in these energy units is $`-1/2`$. The dimensionful density, where it exists, is the density of $`X`$ divided by $`MV^2c/4`$, evaluated at $`4\Delta E/(MV^2c)`$.

Point the incoming velocity along $`z`$. Use rotational invariance to choose the unperturbed separation and relative velocity at a reference epoch as

```math
r_0=(l,0,q),\quad w_0=(q\cos\phi,\sin\phi,-l\cos\phi),\quad l=\sqrt{1-q^2}.
```

The incoming measure is

```math
d\mu=\frac{dq}{2}\frac{d\phi}{2\pi}\frac{d^2b}{\pi B_*^2},
 \quad -1<q<1,\quad 0\le\phi<2\pi,\quad |b|\le B_*.
```

The impact vector is transverse. Any shift of the unperturbed binary epoch depending only on incoming outer data preserves the Haar law of the frame. In particular the monopole time delay need not be a finite delay relative to a free straight line at infinity.

Let $`r`$ be the separation of the original stars and $`R`$ the position of the intruder relative to their barycenter. For $`f(y)=y/|y|^3`$ put $`f_\pm=f(R\mp r/2)`$. The Jacobi equations and the work observable are

```math
\ddot r=-f(r)+\eta(f_+-f_-),\qquad
 \ddot R=-\tfrac{1+\eta}{2}(f_++f_-),\qquad
 X=\tfrac U2\int_{-\infty}^{\infty}\dot r\cdot(f_+-f_-)\,dt.
```

The last identity follows by differentiating $`|\dot r|^2/2-1/|r|`$. Use it on exits in the specified channel. Let $`I`$ be one on such exits and zero otherwise. Check the original pair and outward escape at infinity, with

```math
e<1/2,\qquad U_{\rm out}^2=U^2-\frac{1+\eta}{2\eta}e>0
```

by total energy conservation. The exact conditional CDF is

```math
\boxed{F_X(x)=\frac{\int I\,\mathbf 1_{\{X\le x\}}\,d\mu}{\int I\,d\mu}}.
```

On rejected trajectories the numerator integrand is defined to be zero. This gives a four-dimensional computable quadrature with the Newtonian flow as kernel and includes exchanges, disruptions and captures in the rejection rule. It specifies finite parameters even when a straight trajectory would be inaccurate. The next two reductions remove the need for three-body integration in their respective asymptotic regions.

## 2. Bulk, including penetrating flybys

At fixed generic initial data, freeze the circular orbit as the perturber passes and integrate along $`(b,Ut)`$. The longitudinal impulse vanishes. The vector kick on the relative velocity is $`cF`$, with

```math
d_\pm=b\mp(l/2,0),\qquad
 F=d_+/|d_+|^2-d_-/|d_-|^2
```

and zero third coordinate. Retaining the square of the impulse would give $`X=w_0\cdot F+c|F|^2/2`$. This square is only a recoil estimate away from close encounters, since motion of the stars also corrects the impulse. The leading variable is $`X_0=w_0\cdot F`$. Conditional on $`(q,b)`$ it is a random phase times the amplitude

```math
A=\sqrt{q^2F_x^2+F_y^2}.
```

In particular, with $`\langle\cdot\rangle`$ denoting integration over $`q,b`$ alone,

```math
p_0(x)=\left\langle\frac{\mathbf 1_{\{|x|<A\}}}{\pi\sqrt{A^2-x^2}}\right\rangle,\qquad
 S_0(x)=P(|X_0|>x)=\left\langle\frac2\pi\arccos\min(1,x/A)\right\rangle,\quad x\ge0 .
```

Zero amplitudes have measure zero. These integrals have no fitted constants. The strict limit uses $`B_*=1`$. Keeping the problem's $`B_*`$ in this approximation is useful for finite-speed comparisons, with no claim of complete accuracy at order $`U^{-2}`$.

To see the sense of convergence, fix a finite longitudinal range $`|Ut|\le L`$ around the passage and exclude a fixed neighborhood of the two projected hits. In the rescaled time the binary velocity changes by $`O_L((1+\eta)/U)`$ and the outer slope changes by $`O_L((1+\eta)/U^2)`$ with constants depending on the exclusion radius. Continuous dependence in this regular region gives the straight work integral. The remote part of the work in $`X`$ is $`O(L^{-2})`$ by the differential $`O(|R|^{-3})`$ force. Here the binary stays in a bounded neighborhood of its circular orbit in orbital elements and the outer radial speed outside the range is bounded below by a constant times $`U`$. This also follows by bootstrapping energy and angular momentum of the pair with the integrable tidal force and bounding the outer acceleration by $`O(|R|^{-2})`$. One may choose the epoch at a fixed incoming plane, compensating any phase offset by the uniform frame law. Take $`U\to\infty`$ with $`\eta`$ small and bounded, then enlarge $`L`$ and shrink the exclusion radius. Its probability is of order the squared radius. The retained probability tends to one and the displayed law is the weak limit. Weak convergence alone cannot predict extreme quantiles or moments.

## 3. Why the apparent power law, and how it ends

Near one projected star at distance $`s\ll1`$, the other pole gives a bounded correction for separated projections. For the two disks together $`dP=4s\,ds/B_*^2`$. At fixed radius the direction in the impact plane is uniform and independent of an isotropic relative velocity. Thus the signed leading projection is $`t/s`$ with $`t`$ uniform on $`[-1,1]`$. This uses the isotropy **after** averaging over the binary. The area of overlap of two target disks of order $`s`$, averaged over orientations, is $`O(s^4)`$ since the projected separation must also be of order $`s`$. Consequently

```math
S_0(x)\sim\frac{4}{B_*^2}\int_0^{1/x}s(1-xs)\,ds
 =\frac{2}{3B_*^2x^2},\qquad
 p_0(\pm x)\sim\frac{2}{3B_*^2x^3}.
```

Equivalently, rescale the distance to each pole by $`x`$ and use $`|F|\le 2/\min|d_\pm|`$ to localize the exceedance. For the density one can change variables radially in each separated pole sector, or use the kick density below in the overlap regime. The short-distance power differs from an extrapolation of a distant tidal kick down to zero **barycentric** impact parameter.

For very close passages define

```math
\ell=\frac{1/2+\eta}{U^2},\qquad D=\frac c\ell=\frac{2\eta U}{1/2+\eta}.
```

Here $`s`$ means the impact parameter of the **local incoming relative asymptote** at the struck star. The Rutherford/Kepler scattering angle obeys $`\tan(\chi/2)=\ell/s`$ to leading order. The kick length on that star, and hence on the relative velocity when only it is hit, is

```math
K=\frac{2\eta U}{1/2+\eta}\sin(\chi/2)
   =\frac{c}{\sqrt{s^2+\ell^2}},\quad 0<K\le D.
```

Using the undeflected impact distance to the star frozen at the barycentric epoch in a trajectory-by-trajectory comparison can be quite wrong. Its position moves by order $`1/U`$, larger than $`\ell`$. For the **probability** one can translate the disk. Away from double alignments the incoming velocity relative to the moving star differs fractionally by $`O(1/U)`$. In a matching sphere of radius $`r_m`$ with $`\max(s,\ell)\ll r_m\ll1`$ the smooth external accelerations are negligible during the near passage. Outside the sphere the incoming map has the star-motion correction and a focusing derivative of order $`\ell/r_m`$ from the near force, plus a vanishing smooth correction from the companion for separated projections. Thus the local impact-area Jacobian tends to one. Translations remain well inside the sampling disk. One can first keep a fixed separation of the projections and take a small fixed matching sphere, then let the exceptional orientations and sphere shrink. A second close hit on exit requires aiming at the other star in a vanishing solid angle, and is outside this leading single-hit approximation. This is an asymptotic matching argument, not an exact exclusion of multiple hits.

For fixed $`K`$ the direction of the kick now has a longitudinal part. Its leading orientation relative to the binary velocity still has a uniform cosine by the same isotropy: the kick direction at fixed local azimuth and deflection is independent of the binary frame at leading order. The change in binary specific energy is

```math
e=Kt+K^2/2,\qquad dP_{\rm area}=\frac{4c^2}{B_*^2}K^{-3}\,dK .
```

Do not extend the latter to the bulk and normalize it as a probability. It is the close part of an area measure. Integrating the uniform density $`1/(2K)`$ over the permitted kick lengths gives the signed wing density per unit $`e`$ before division by survival probability:

```math
\boxed{\displaystyle
 p_{\rm in}(e)=\frac{2c^2}{3B_*^2}
  \left[K_l^{-3}-K_h^{-3}\right]_+,\quad
 K_l=|\sqrt{1+2e}-1|,\qquad
 K_h=\min(D,1+\sqrt{1+2e}).}
```

Use for $`|e|\gg c`$, $`e>-1/2`$ and set the expression to zero if the interval is empty. For the retained law restrict to $`e<1/2`$ and escape. In the fast-light regime escape is automatic in this model: even the unrestricted positive endpoint $`D+D^2/2`$ divided by $`2\eta U^2/(1+\eta)`$ is $`O(1/U+\eta)`$. A numerically stable way to evaluate the wings for $`y>0`$ is

```math
R_\pm(y)=\frac{4c^2}{B_*^2}\int_0^D
 \operatorname{clip}_{[0,1]}\left(\tfrac12\pm K/4-y/(2K)\right)K^{-3}\,dK .
```

The two retained tails are $`(R_+(y)-R_+(1/2))/(1-R_+(1/2))`$ and $`R_-(y)/(1-R_+(1/2))`$ for $`y<1/2`$. The subtraction removes disrupted systems. For $`y\ge1/2`$ both vanish in this approximation.

Three consequences clarify the range.

* In $`1\ll x=|e|/c\ll\min(c^{-1},\ell^{-1})`$ the two descriptions match with signed density $`2/(3B_*^2 x^3)`$ in $`X`$. The contribution of a broad matched range to the second moment is logarithmic, with coefficient $`4/(3B_*^2)`$ per unit $`\log x`$.
* For $`D\ll1`$, deflection cuts off the impulse first. Neglecting recoil gives $`p_X(\pm x)\simeq 2(x^{-3}-\ell^3)/(3B_*^2)`$ in the wings below $`1/\ell`$, rounded in the full dynamics. For $`D`$ of order one or larger, recoil and survival selection are indispensable.
* The inner model extends positively to $`\min(1/2,D+D^2/2)`$ and negatively down to $`-D+D^2/2`$ for $`D<1`$ or $`-1/2`$ for $`D\ge1`$. The positive binding cutoff is exact. The negative floor is a consequence of kicking at unit separation. It is **not** a hard lower bound derived for arbitrary finite-time three-body encounters.

The exact CDF in Section 1 covers the transition between these approximations. In particular the outer and inner densities should not be added, which would count their common wings twice.

## 4. Numerical test of the conditional law and the fit

I tested the Newtonian quadrature directly. The cutoff here is exactly the one in the question, including its choice of $`M`$ rather than $`M+m`$. The outer **orbit** uses total mass $`1+\eta`$. At $`z=-L`$ its monopole position is $`(f b,-L)`$ with $`r_*=\sqrt{L^2+f^2|b|^2}`$ and $`f=1-(1+\eta)f^2/[U^2(r_*+L)]`$, obtained from the eccentricity vector. The incoming velocity in `work.cpp` has asymptotic speed $`U`$ and angular momentum magnitude $`U|b|`$. Rotating the binary by $`-L/U`$ just sets the phase convention. Evolve to outbound $`|R|\ge L`$, integrating the work along with the orbits. Recenter the outer coordinate on a nearby star to resolve the smallest separations without subtractive loss. Check against the final Kepler energy difference, and check total energy and escape independently.

For each parameter set the code uses 200,000 independent proposals. Mix the uniform disk (weight 0.4) with two disks (0.3 each) of radius 0.36 centered at the transverse positions of the unperturbed stars at the respective straight-track plane crossings. Each added disk has planar density

```math
\frac{1}{\pi\log(1+0.36^2/\ell^2)(s^2+\ell^2)} .
```

All fit inside the target. Divide the target density by the **sum** of the weighted proposal densities and use these weights $`w`$ in the ratio in Section 1. Focusing errors in the proposal centers do not bias the target. For a tail event $`J`$, $`W=wI`$, the reported sampling SE is the sample standard deviation of $`W(J-\hat P)`$ divided by $`\sqrt N\,\bar W`$. A zero observed count gives no evidence of an exact zero. For the straight result use eight independently scrambled Sobol sets of size $`2^{17}`$, integrating over the phase analytically. The output reports the spread of these estimates.

Compare $`P(|X|>x\mid I=1)`$ with a centered Student law of $`\nu=2.29`$, the empirical shape reported by [Bhalla et al.](https://arxiv.org/pdf/2507.16894) around Eq. (22). I recalibrate the scale on **these** conditional data by matching the variance as in their procedure, or by matching the median absolute value to test the core separately. This is a test of transfer of the shape to the specified experiment.

| $`U`$ | $`\eta`$ | $`D`$ | sd of $`X`$ | scale from variance | scale from median | folded CDF sup errors, respectively |
|---:|---:|---:|---:|---:|---:|---:|
|10|0.0001|0.00400|2.448|0.871|0.816|0.0318, 0.0141|
|25|0.0001|0.0100|2.912|1.036|0.823|0.1016, 0.0168|
|50|0.008|1.575|3.021|1.075|0.827|0.1149, 0.0193|
|100|0.0001|0.03999|3.471|1.235|0.825|0.1693, 0.0179|
|100|1/98|4|3.127|1.113|0.821|0.1312, 0.0161|

For $`U=25`$, $`\eta=10^{-4}`$, representative two-sided exceedances are as follows. The last two columns use the two fitted scales above.

| $`x`$ | direct ± SE | straight | close | Student variance | Student median |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.32393 ± 0.00145 | 0.32443 | — | 0.42505 | 0.33475 |
| 2 | 0.12731 ± 0.00082 | 0.12661 | — | 0.17697 | 0.11979 |
| 4 | 0.03935 ± 0.00033 | 0.03964 | 0.04153 | 0.04894 | 0.03021 |
| 16 | 0.002622 ± 0.000026 | 0.002618 | 0.002595 | 0.002302 | 0.001363 |
| 128 | (3.937 ± 0.047) e−5 | 4.062 e−5 | 3.937 e−5 | 1.984 e−5 | 1.171 e−5 |
| 512 | (1.644 ± 0.032) e−6 | 2.535 e−6 | 1.607 e−6 | 0.830 e−6 | 0.490 e−6 |
| 1024 | (5.79 ± 0.42) e−8 | 63.35 e−8 | 5.46 e−8 | 16.97 e−8 | 10.02 e−8 |

For instance, using 10% relative accuracy on this grid, the median fit works at 0.5, 1 and 2 but already misses at 4. A small folded CDF error does not control rare-event relative error. The Student survival decays like $`x^{-2.29}`$ instead of $`x^{-2}`$ in the common wings. At 128 it is too small, yet at 1024 it is too large as deflection cuts off the wing. The turnover moves with speed: at $`U=10`$ already at 128 the direct, straight and close probabilities are $`1.211,3.996,1.178`$ in units of $`10^{-5}`$.

For $`U=50,\eta=0.008`$ the observed disruption probability was $`(2.630\pm0.051)10^{-7}`$ vs $`2.660\,10^{-7}`$ from the inner integral. This is after importance weighting the 6,627 rejected proposals. All outgoing outer energies were positive. For $`e>0.25`$ and $`e<-0.25`$, respectively, the retained probabilities were $`(6.069\pm0.125)10^{-7}`$ and $`(1.842\pm0.060)10^{-7}`$, compared with $`6.109`$ and $`1.928`$ in the same units from the inner law. A symmetric fit thus misses a factor of about 3.3 between the two retained tails.

**Accuracy checks.** With $`L=48`$ and adaptive Dormand–Prince integration at nominal tolerance $`2\,10^{-10}`$, rerunning flagged tracks more tightly, the largest final total-energy drift divided by the incoming outer kinetic energy was below $`3\,10^{-8}`$ over all main samples. The maximum difference of work and endpoint estimates of $`X`$ divided by $`1+|X|`$ was below $`10^{-5}`$. Changing nominal tolerance to $`10^{-11}`$ on 12,000 proposals per case changed no reported classifications at thresholds 1, 16 and 128. On the same subsets, changing $`L`$ to 120 moved the two-sided probabilities there by at most $`1.69\,10^{-4},3.63\,10^{-6},2.49\,10^{-7}`$ respectively. The printed changes are signed, and include the small epoch shift. These are diagnostics, not rigorous error bars for the infinite-time scattering map. Results and seeds are in [output.txt](output.txt) and [check.py](check.py). The asymptotic law is intended for point masses, circular equal components and the stated sampling. Physical radii or an imposed minimum distance would change its far wings.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
