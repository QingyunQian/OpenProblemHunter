# When a sky fluctuation beats a homogeneous change

The initial fluctuation amplitude per logarithmic interval $`A`$ and the total displacement $`L`$ control the ordering for a linear response. Even a strictly monotone drift can be overtaken more than once. I give the explicit comparison and redshift tables here, with three further results.

* [Global classification in pure radiation](radiation.md). With a linear potential and $`A/L=2`$, all $`\ell\ge2`$ have a single threshold $`z_\ell`$. The normalized redshift $`z_\ell/\sqrt{\ell(\ell+1)}`$ increases strictly to $`0.64718819080382\ldots`$. The dipole changes winner twice.
* [Multiple reversals](multiple.md). For $`A/L=6`$ in pure radiation the same field has exactly three crossings at $`\ell=5`$. For $`A/L=15`$ the mixed backgrounds give three sign changes already between $`z=9.5`$ and $`13.5`$ at $`\ell=10`$. The first result is certified, the second numerical. In all three examples the switch count is unbounded if we allow arbitrary multipoles, ratios and redshifts with no spectral cutoff.
* [Endpoint laws and robustness](endpoints.md). I derive the near- and far-shell asymptotes with spectral tilt, show which limits change with a finite ultraviolet cutoff and re-evaluate the large-angle predictions for four initial spectra.

![Critical initial amplitude divided by homogeneous displacement, with a detail of repeated crossings and the pure radiation threshold sequence](sky.svg)

The upper curves are numerical for the linear potential. The inset magnifies the shallow oscillation on the green curve. The lower points use the independent pure radiation formula. Rebuild with `python3 -IB plot.py`.

## Comparison in observable units

I use a thin shell, first order in field fluctuations and the dimensional power convention in PC-4952. Let $`\phi_i`$ be the initial homogeneous field, $`\phi_0=\bar\phi(0)`$ and for now $`X_0=X(\phi_0)\ne0`$. Use an initially scale-invariant field with dimensionful rms per logarithmic interval $`A`$ and a regular linear transfer $`T`$,


```math
P_\phi(k,z)=2\pi^2 A^2 k^{-3}|T(k,z)|^2.
```


For example $`A=H_{\rm inf}/(2\pi)`$ in the ideal light canonical spectator limit. For $`\ell\ge1`$ define a dimensionless transfer factor


```math
G_\ell^2=2\ell(\ell+1)\int_0^\infty j_\ell(kr)^2 |T(k,z)|^2\,\frac{dk}{k}.
```


Inserting the power spectrum gives the two amplitudes in the question,


```math
\mathcal A_\ell=\frac{|X'(\bar\phi)|}{|X_0|}\,A G_\ell,\qquad
\mathcal B=\frac{|X(\bar\phi)-X_0|}{|X_0|}.
```


In particular the exact first-order boundary is $`A G_\ell |X'(\bar\phi)|=|X(\bar\phi)-X_0|`$. It compares the *local slope* with the *integrated* drift. A non-flat initial spectrum with dimensionless shape $`S(k)`$ multiplies the integrand by $`S(k)`$. A local reference offset changes $`X_0`$ in these same two expressions. No ratio of vanishing signals is needed.

For $`X/X_0=1+\beta(\phi-\phi_0)`$ with nonzero slope, set $`L=|\phi_i-\phi_0|`$, $`F=|\bar\phi-\phi_0|/L`$ for $`L>0`$. Then


```math
(\mathcal A_\ell,\mathcal B)=(|\beta| A G_\ell,|\beta|L F),\qquad
\text{fluctuations larger}\ \Longleftrightarrow\ A/L> F/G_\ell
```


where $`G_\ell>0`$. The **size** of the coupling sets both amplitudes and cancels at the boundary. Below I compute the boundary and the amplitudes for two field histories from redshift one to recombination.

## Background and perturbations evolved together

Use units $`c=1`$, $`y=H_0\eta`$, $`k`$ in units of $`H_0`$ and $`a=1/(1+z)`$, with $`a=1`$ today. Dots in this solution denote $`y`$ derivatives. Specify a flat radiation, pressureless matter and cosmological constant expansion by


```math
\dot a=q(a)=\sqrt{\Omega_r+\Omega_m a+\Omega_\Lambda a^4},\quad
(\Omega_r,\Omega_m,\Omega_\Lambda)=(0.00009,0.30,0.69991).
```


These are chosen model inputs. Thus $`y(a)=\int_0^a ds/q(s)`$ and $`r=y(1)-y(a)`$ in the same units. A canonical test field is evolving on this background. Its variable energy density, metric sourcing of its perturbations and environmental screening are neglected. One can make its dynamical energy arbitrarily small at fixed $`A/L`$ by scaling field excursions and $`A`$ together. A constant offset of its potential can be included in $`\Omega_\Lambda`$.

* **Linear potential** $`V=V_0+f\phi`$. Take $`\bar\phi=\phi_i-(f/H_0^2)b`$ with $`\ddot b+2(\dot a/a)\dot b=a^2`$, $`b(0)=\dot b(0)=0`$ at the initial conformal time. Then $`L=|f|b(y(1))/H_0^2`$, $`F=1-b(y(a))/b(y(1))`$. The mass parameter below is $`\mu=0`$.
* **Quadratic potential** $`V=V_0+m^2\phi^2/2`$, $`\mu=m/H_0=1.3`$. Use $`\bar\phi=\phi_i b`$, $`\ddot b+2(\dot a/a)\dot b+\mu^2a^2 b=0`$, $`b(0)=1`$, $`\dot b(0)=0`$. Now $`L=|\phi_i||1-b(y(1))|`$, and $`F=|b(y(a))-b(y(1))|/|1-b(y(1))|`$.

For each model the same Klein–Gordon equation linearized around the background gives


```math
\ddot T+2(\dot a/a)\dot T+(k^2+\mu^2a^2)T=0,\quad
T(k,0)=1,\quad\dot T(k,0)=0 .
```


The initial conditions select the regular solution. The perturbations have no external stochastic forcing following initialization. The expansion history gives $`y(1)=3.242594`$. The two excursion factors are $`L/(|f|/H_0^2)=0.1415813`$ and $`L/|\phi_i|=0.2218718`$ respectively.

## Results

The numbers multiplying $`|\beta|L`$ and $`|\beta|A`$ for the linear potential are

| $`z`$ | $`F`$ | $`G_1`$ | $`G_2`$ | $`G_5`$ | $`G_{10}`$ |
|---:|---:|---:|---:|---:|---:|
| 1 | .80407 | .29213 | .066249 | .005960 | .001754 |
| 2 | .93763 | .50436 | .19412 | .02095 | .005669 |
| 3 | .97319 | .64233 | .32733 | .04171 | .01093 |
| 5 | .99199 | .78568 | .53665 | .09196 | .02413 |
| 10 | .99870 | .89785 | .75961 | .31859 | .06719 |
| 30 | .99994 | .96769 | .91943 | .72144 | .35256 |
| 100 | 1.0000 | .99066 | .97587 | .90898 | .75263 |
| 1100 | 1.0000 | .99940 | .99838 | .99330 | .97954 |

For the quadratic potential they are

| $`z`$ | $`F`$ | $`G_1`$ | $`G_2`$ | $`G_5`$ | $`G_{10}`$ |
|---:|---:|---:|---:|---:|---:|
| 1 | .79168 | .27701 | .063037 | .005944 | .001753 |
| 2 | .93304 | .49600 | .19067 | .02089 | .005666 |
| 3 | .97115 | .63783 | .32478 | .04160 | .01093 |
| 5 | .99136 | .78409 | .53547 | .09179 | .02413 |
| 10 | .99860 | .89757 | .75936 | .31846 | .06719 |
| 30 | .99994 | .96767 | .91941 | .72143 | .35255 |
| 100 | 1.0000 | .99066 | .97586 | .90898 | .75263 |
| 1100 | 1.0000 | .99940 | .99838 | .99330 | .97954 |

For example, choose $`|\beta|L=10^{-6}`$, $`|\beta|A=2\times10^{-6}`$. In the linear-potential case at $`z=1`$ the quadrupole amplitude is $`1.325\times10^{-7}`$ compared with $`8.041\times10^{-7}`$ drift. At $`z=10`$ it is $`1.519\times10^{-6}`$ compared with $`9.987\times10^{-7}`$. Here are directly checked sign brackets for $`2G_\ell-F`$ (negative at the lower end, positive at the upper).

| $`\ell`$ | linear potential | quadratic potential |
|---:|---:|---:|
| 1 | 1.74–1.77 | 1.79–1.81 |
| 2 | 4.50–4.52 | 4.52–4.54 |
| 5 | 15.13–15.17 | 15.13–15.17 |
| 10 | 42.85–42.94 | 42.85–42.94 |

The brackets give numerical crossings by continuity. No monotonicity assumption is required for the tabulated comparisons. Changing $`A/L`$ changes the answer. At $`A/L\le1`$ all displayed redshifts and multipoles favour drift, whereas above $`1.021`$ all four at recombination favour fluctuations in both models. A nearly frozen homogeneous field can therefore reverse the ordering without needing a large coupling. At high redshift the modes dominating small $`\ell`$ undergo little subhorizon evolution. At low redshift the same multipole on a smaller sphere samples larger $`k`$ with more damping.

## Zeros and nonlinear couplings

1. For a constant potential with regular constant background, $`D=0`$ at every $`z`$. The angular amplitude for a linear coupling is exactly $`|\beta|A G_\ell`$ with the **first** transfer table. For example at $`z=1`$ it is $`0.066249|\beta|A`$ for the quadrupole against zero. If $`z=0`$ the shell has radius zero and both amplitudes vanish for every $`\ell>0`$.
2. For $`X/X_0=1+\beta u+\gamma u^2/2`$, $`u=\bar\phi-\phi_0`$, compare $`|\beta+\gamma u| A G_\ell`$ with $`|\beta u+\gamma u^2/2|`$. Choose $`\gamma=-2\beta/u(z_*)`$ at a desired nonzero excursion. The drift vanishes at $`z_*`$, yet the angular amplitude is $`|\beta| A G_\ell(z_*)`$. At $`u=u(z_*)/2`$ the angular signal vanishes at first order and the drift is $`|\beta u(z_*)|/4`$. If both the drift and slope vanish, both quantities specified in the problem are zero at this order. Predicting the leading higher-order anisotropy then requires additional statistics and a range of scales.
3. For $`X/X_0=\exp(\beta u)`$ the criterion becomes $`|\beta| A G_\ell>|1-e^{-\beta u}|`$, which also distinguishes the two drift signs.

The perturbative expression is the linear shell spectrum specified in the question. For it to describe an actual nonlinear coupling, the higher Taylor terms must be negligible over the field fluctuations of interest. A scale-invariant spectrum over an infinite range is a limit for the $`\ell>0`$ integrals. For an actual background reference and nonlinear field products physical cutoffs are appropriate.

## Accuracy and independent checks

The calculation uses a single conformal clock for background and modes. `check.py` runs two grids with $`K=128,256`$, 8 and 12 Gauss–Legendre nodes per unit $`k`$ interval and DOP853 relative tolerances $`3\times10^{-9}`$ and $`3\times10^{-10}`$. It prints the direct amplitudes in units of the two input normalizations, crossover thresholds, sign margins and convergence diagnostics. It also solves the exact check case $`\Omega_m=1`$, $`a=(y/2)^2`$, $`b=2a^3/27`$ for the linear potential. Direct substitution yields $`T=3j_1(ky)/(ky)`$, with its continuous value at zero. A normalization check comes from $`\int j_\ell(x)^2 dx/x=1/[2\ell(\ell+1)]`$ on the positive axis. Indeed the two derivative recurrences for $`j_\ell`$ give $`\int j_\ell j_{\ell+1}\,dx=\ell\int j_\ell^2 dx/x=(\ell+2)\int j_{\ell+1}^2 dx/x`$ for $`\ell>0`$, and $`\int j_0 j_1\,dx=1/2`$ starts the recursion. Completely frozen scale-invariant modes have $`G_\ell=1`$ for any positive radius.

For a high-$`k`$ bound use $`\omega^2=k^2+\mu^2a^2`$. Differentiating $`T^2+\dot T^2/\omega^2`$ shows it is nonincreasing for $`k>0`$. Thus $`|T|\le1`$ and $`|\dot T|\le\omega`$. Write $`v=aT`$ so $`\ddot v+k^2v=(\ddot a/a-\mu^2a^2)v`$. At $`y_*=1/K`$ let $`a_*=a(y_*)`$. For $`k\ge K`$ the norm $`\sqrt{v^2+\dot v^2/k^2}`$ there is at most


```math
B_*=\sqrt{a_*^2+\left(q(a_*)/K+a_*\sqrt{1+\mu^2 a_*^2/K^2}\right)^2}.
```


By differentiating this norm its logarithmic growth rate is bounded by $`(\ddot a/a+\mu^2a^2)/(2K)`$. Hence at any tabulated time $`y>y_*`$ use


```math
U=\min\{1,(B_*/a(y))\exp[\int_{y_*}^y(\ddot a/a+\mu^2a^2)\,dy'/(2K)]\},\qquad |T|\le U .
```


The finite spherical Hankel expansion gives $`|j_\ell(x)|\le e^{\ell(\ell+1)/(2x)}/x`$, since each factorial product in term $`s`$ is $`\prod_{i=0}^{s-1}[\ell(\ell+1)-i(i+1)]\le[\ell(\ell+1)]^s`$ before dividing by $`s!(2x)^s`$. It follows that the omitted part of $`G_\ell^2`$ is at most


```math
\ell(\ell+1)U^2 e^{\ell(\ell+1)/(Kr)}/(Kr)^2 .
```


The corresponding bound on $`G_\ell`$ is this expression divided by twice the positive retained amplitude. The larger grid gives a tail allowance below $`1.1\times10^{-6}`$ in absolute amplitude. The largest observed change under grid refinement is below $`3.2\times10^{-7}`$, compared with the smallest endpoint margin above $`7.7\times10^{-4}`$. The truncation bound is analytic. The finite-interval integration and evolution have numerical convergence checks.

## Context

[Uzan's review](https://arxiv.org/abs/1009.5514) and the [subsequent survey](https://arxiv.org/abs/2410.07281) frame the distinction between spatial and temporal variation. [Silva et al.](https://arxiv.org/abs/1310.2152) model density-dependent spatial variation. [O'Bryan et al.](https://arxiv.org/abs/1306.1232) and [Smith et al.](https://arxiv.org/abs/1808.07486) discuss CMB constraints on angular variation. The calculation here is a joint background and mode prediction at specified redshifts. It does not fit an observed CMB spectrum or compare survey noise.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
