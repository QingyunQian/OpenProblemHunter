# Single-coordinate moments in the critical random Lorentz gas

## Answer and status of the physical inputs

Write $`\tau=\hat t`$ and use the RLG density and radius in the question. In equilibrium infinite-dimensional dynamical mean-field theory (DMFT) the answer is, for every fixed positive integer $`m`$,


```math
M_{2m}(\tau)=(2m-1)!!\ \Delta(\tau)^m,\qquad
M_{2m}(\infty)=(2m-1)!!\ \Delta_*^m,\qquad
\frac{M_4(\infty)}{M_2(\infty)^2}=3. \tag{1}
```


Here $`\Delta`$ is the dimensionless tracer MSD, $`\lim_{d\to\infty}d\,\mathbb E|r|^2`$. The critical $`\Delta_*`$ is about 2.30672 in this convention. Two issues arise in applying the established physics to the question. A weak distributional limit alone could miss a contribution from rare paths to a high moment. Also a diverging fluctuation on the scale of the four-point susceptibility need not cause a divergence of (1).

Here are the inputs used and their precise strength.

1. Use the equilibrium DMFT **one-coordinate law at each fixed finite scaled lag**, including at the fixed critical density. Only convergence in distribution is needed. Equivalently one can use self-averaging of the finite-lag scaled squared norm in probability. Section 1 proves the equivalence in this setting and handles high moments and speed conventions.
2. Use the usual **dynamical** critical caging solution, i.e. approach to the nonzero plateau at the fold. Section 3 evaluates that solution and proves the fold is at a unique finite, positive cage size. The self-consistent stationary equation alone would not select a dynamical branch.

These are the physical inputs of the infinite-dimensional theory, detailed below. No hypothesis on the kurtosis, on $`1/d`$ corrections or on moment convergence is used. This is a mean-field solution with an exact implication from those inputs. It leaves open a first-principles probability theorem deriving the hard-obstacle DMFT and critical relaxation from the Poisson billiard. The finite-lag bounds in Section 1 hold directly for the billiard.

## 1. A uniform bound and a criterion for taking the limit

Let $`R_d=r(\tau/\sqrt d)`$, $`X_d=d R_{d,i}`$, $`Y_d=d|R_d|^2`$. Both the vacancy conditioning and the joint law with the incident velocity respect rotations. In the annealed law write $`R_d=|R_d|U`$, with $`U`$ uniform on the sphere and independent of the norm (one can supply a fresh direction on the zero event). Then $`X_d=\sqrt{Y_d}\sqrt d\,U_i`$. Speed one implies $`0\le Y_d\le\tau^2`$ path by path. For $`d\ge2`$, using $`U_i^2\sim{\rm Beta}(1/2,(d-1)/2)`$ gives


```math
\mathbb E|X_d|^{2m}
=(2m-1)!!\prod_{j=0}^{m-1}\frac{d}{d+2j}\,\mathbb E Y_d^m
\le (2m-1)!!\,\tau^{2m}. \tag{2}
```


In particular the next even moment is bounded uniformly in $`d`$, so all the indicated powers are uniformly integrable. In fact, summing the positive series gives $`\mathbb E e^{a X_d^2}\le (1-2a\tau^2)^{-1/2}`$ for $`0\le 2a\tau^2<1`$. This also handles rare paths. The bounds hold at *any* obstacle intensity and on compact lag intervals, without any independence assumption about displacement coordinates. At $`\tau=0`$ all positive moments vanish.

For fixed $`\tau`$, every subsequence of $`Y_d`$ has a further weak limit $`W`$ in $`[0,\tau^2]`$. On this further subsequence $`X_d`$ converges in law to $`\sqrt W Z`$ with $`Z`$ independent standard normal, by normalizing a vector of independent normals to construct $`U`$. Thus the coordinate characteristic function is the Laplace transform of $`W`$ at $`k^2/2`$. A centered Gaussian limit of variance $`\Delta(\tau)`$ forces every such $`W`$ to be the same constant $`\Delta(\tau)`$ by uniqueness. The converse follows by the same representation. This explains exactly which self-averaging is needed. From (2), or by uniform integrability, the first equality of (1) follows. Knowing only the limit of $`\mathbb E Y_d`$ would be insufficient.

### Maxwellian and fixed speeds

Choose the same origin, configuration and initial direction for both experiments and take the independent Maxwellian speed $`A=|G|/\sqrt d`$ with $`G`$ standard Gaussian in $`d`$ dimensions. Specular reflection only reparametrizes the path, so the new position at scaled lag $`\tau`$ is the old one at $`A\tau`$. Conditional on $`A`$, their difference is isotropic and of length at most $`|A-1|\tau/\sqrt d`$. In particular


```math
\mathbb E|X_d(A\tau)-X_d(\tau)|^{2m}
\le(2m-1)!!\,\tau^{2m}\,\mathbb E|A-1|^{2m}.
```


At order two the last expectation is at most $`\mathbb E(A^2-1)^2=2/d`$. For every fixed higher order it also vanishes by the law of large numbers and the bounded still higher moments of $`|G|^2/d`$. Thus the same weak law applies. The conditional angular average matters since a coordinatewise speed bound alone would lose a factor $`\sqrt d`$.

## 2. What the dynamical equations say

In [Biroli et al., Sec. III, Eqs. (47)–(50)](https://arxiv.org/pdf/2102.12019) the equation for a free tracer coordinate is linear with a deterministic self-consistent memory and a Gaussian force. Their calculation is displayed for overdamped motion, with the inertial extension explained near (30). See also the Newtonian coordinate derivation in [Liu et al., (4), (7)–(9) and Applications](https://arxiv.org/pdf/2108.02378), and the description of Gaussianity in [Charbonneau, Hu and Morse, Sec. I](https://arxiv.org/pdf/2312.07643). The nonlinear process with a distinguished obstacle in (55)–(57) of the first reference determines the kernel. Using that process as the free Cartesian coordinate would give a different moment problem.

In scaled time and with the velocity variance normalized to one, the Newtonian coordinate dynamics have the form


```math
\dot X=V,\qquad \dot V=-(K*V)+\eta,\qquad
X(0)=0,\qquad \langle V(0)^2\rangle=1.
```


Here the convolution is causal, including any instantaneous collisional friction, and the equilibrium Gaussian force has the corresponding fluctuation-dissipation covariance. In this description it is orthogonal to the initial Maxwell velocity, with the joint Gaussian initialization. For the causal response $`g`$ with $`g(0)=1`$, $`\dot g=-K*g`$, put $`h(t)=\int_0^t g(s)\,ds`$. Then $`X(\tau)=h(\tau)V(0)+(h*\eta)(\tau)`$ is centered Gaussian. By stationarity $`g(t)=\langle V(t)V(0)\rangle`$ and


```math
\Delta(\tau)=2\int_0^\tau(\tau-s)g(s)\,ds.
```


This gives the weak law used above in DMFT. The formulas use only the limiting coordinate process. In particular they need no expansion uniform in the relaxation time near arrest.

**A bound even before assuming dephasing.** Suppose the caging memory has $`\lim_{s\downarrow0}s\widetilde K(s)=k>0`$, with tilde denoting Laplace transform. Write $`g(t)=\int\cos(\omega t)\,\mu(d\omega)`$ by stationarity, with a probability spectral measure. For $`s>0`$,


```math
\int\frac{\mu(d\omega)}{s^2+\omega^2}
=\frac{\widetilde g(s)}s=\frac1{s^2+s\widetilde K(s)}.
```


Monotone convergence gives $`\int\omega^{-2}\mu(d\omega)=1/k`$. Consequently $`\Delta(\tau)=2\int(1-\cos(\omega\tau))\omega^{-2}\mu(d\omega)\le4/k`$ for *all* lags of the limiting theory. Its time average converges to $`2/k`$ by dominated convergence. Thus nonzero caging memory already bounds all limiting moments uniformly in lag. An ordinary MSD plateau, when reached, must equal $`2/k`$. Decay of the cosine transform of $`\omega^{-2}\mu`$ suffices, for example if that measure has a density. We use the standard critical relaxation input for the ordinary limit, without inferring pointwise convergence just from a zero-frequency pole.

## 3. Critical scale in the RLG convention

Take the critical nonzero solution from [Biroli et al., Eq. (1) and (B11)](https://arxiv.org/pdf/2003.11179), with $`\rho V_d/d=\hat\varphi`$, $`V_d`$ the unit-ball volume. The relation of the RLG dynamics to the localization equation is discussed after (57) of [the cavity derivation](https://arxiv.org/pdf/2102.12019). For background on the fast and persistent memory split and the Newtonian hard-sphere plateau see [Manacorda et al., (12)–(14) and Sec. III](https://arxiv.org/pdf/2002.09216). We use the RLG normalization throughout the evaluation.

Let $`\phi,\Phi`$ be the standard normal density and CDF, $`x=\sqrt{\Delta/2}`$, $`z=(h+x^2/2)/x`$ and $`q=\Phi(z)`$. The equation reads


```math
\frac{1}{2\hat\varphi}=-\Delta\int_{\mathbb R} e^h\log q\,\partial_\Delta q\,dh .
```


Indeed $`-2\Delta\,\partial_\Delta q=(z-x)\phi(z)`$. Substituting and integrating by parts, with Gaussian tails killing the boundary terms, gives


```math
\frac1{\hat\varphi}
=x\int (z-x)\phi(z-x)\log\Phi(z)\,dz
=x\int \phi(z-x)\lambda(z)\,dz=:J(x),\qquad
\lambda(z)=\frac{\phi(z)}{\Phi(z)}. \tag{3}
```


To verify the fold, $`(\log\lambda)''=-1+\lambda(z)(z+\lambda(z))=-{\rm Var}(Z\mid Z\le z)<0`$ for standard normal $`Z`$. This follows by integrating the first two truncated moments. Also $`-1<\lambda'<0`$, so $`\lambda(z)\le\lambda(0)+|z|`$ for $`z<0`$ and $`\lambda(z)\le2\phi(z)`$ for $`z\ge0`$. These bounds justify differentiation and give $`J(0+)=J(+\infty)=0`$ (split the integral at zero and use the Gaussian tails).

For a direct strictness check, normalize $`\phi(z-x)\lambda(z)`$ to a density $`p_x`$. Integration by parts of $`(z-\mathbb E_x z)p_x(z)`$ gives


```math
{\rm Var}_x(z)=1+{\rm Cov}_x(z,(\log\lambda)'(z))<1
```


since the second function is strictly decreasing. Therefore $`(\log J)''=-1/x^2+{\rm Var}_x(z)-1<0`$. There is exactly one maximum and it is nondegenerate. This proves finiteness and strict positivity of the cage size at the first nonzero solution. The attached calculation solves $`J'=0`$ by adaptive quadrature and evaluates the pre-integration-by-parts formula by separate Gauss–Hermite quadrature.

| $`x_*`$ | $`\hat\varphi_d`$ | $`\Delta_*=2x_*^2`$ | $`M_4(\infty)`$ |
|---:|---:|---:|---:|
| 1.07394597 | 2.40338935 | 2.30671988 | 15.96286987 |

Substitution into (1) now answers the question in its specified order of limits. In fact the limiting ratio is 3 at every lag with positive MSD, before the long-time limit is taken.

## 4. Why a divergent susceptibility is compatible with this answer

At finite $`d`$ and positive MSD, write $`K_d=\mathbb E X_d^4/(\mathbb E X_d^2)^2`$. The exact angular identities give


```math
K_d=\frac{3d}{d+2}\left(1+\frac{{\rm Var}(Y_d)}{(\mathbb E Y_d)^2}\right),\quad
\frac{\mathbb E R_{d,i}^2 R_{d,j}^2}{(\mathbb E R_{d,i}^2)^2}-1=\frac{K_d}3-1\quad(i\ne j).
```


Hence $`d\,{\rm Var}(Y_d)/(\mathbb E Y_d)^2=2+(d+2)(K_d/3-1)`$. The limit of $`K_d`$ does not control the rate on the right. For example a finite-lag coefficient of $`1/d`$ could grow without bound with lag. This is the distinction raised in [Local dynamical heterogeneity in glass formers, following (8)](https://arxiv.org/pdf/2109.11822). No conclusion is drawn for lags growing with $`d`$, for the opposite order of limits, or for finite-dimensional percolation.

## 5. Test on actual billiards

The check uses 12,288 independent paths at each of $`d=8,16,24,32,48,64,96,128`$ at the critical density from (3). Lags on the same path are paired. There is no finite container. At the beginning of a flight from $`a`$ along $`v`$, a fresh center whose ball is entered after length $`s`$ has the coordinates


```math
a+\big(s+\sqrt{1-|b|^2}\big)v+b,\qquad b\perp v,\quad |b|\le1 .
```


The Jacobian in $`(s,b)`$ is one, so draw a rate $`\rho V_{d-1}`$ Poisson process in $`s`$ with uniform transverse-ball marks. Initially the unit ball is empty by conditioning. Each subsequent flight starts in the already swept region. Reject candidate centers in the union of earlier swept capsules. Those capsules contain no undiscovered points, and the outside remains Poisson by independent increments, revealing only up to the first encounter. Test all previously hit centers separately for an earlier recollision, reflect at the winner and discard any unused trial beyond the stopping point. The current segment prior to a trial cannot already contain its center since $`s`$ is the entry distance. This implements the conditional law up to floating point and pseudorandom sampling errors. At $`d=128,\tau=8`$ about 55.4% of collisions involve a previously seen center.

We use (2) for angular averaging and also accumulate the first coordinate directly. At fixed $`\tau=8`$ the following are measured ratios, with one bootstrap standard error for $`K_d`$. The sixth-moment ratio uses the cube of the second moment.

| $`d`$ | $`\mathbb E Y_d`$ | $`K_d`$ | SE | sixth ratio | relative radial variance |
|---:|---:|---:|---:|---:|---:|
| 8 | 1.0676 | 4.5148 | .0424 | 44.599 | .8812 |
| 16 | 1.1191 | 3.9203 | .0243 | 32.223 | .4701 |
| 32 | 1.1339 | 3.5007 | .0133 | 23.490 | .2398 |
| 64 | 1.1405 | 3.2621 | .0040 | 19.181 | .1213 |
| 128 | 1.1491 | 3.1384 | .0029 | 17.150 | .0625 |

For a transparent extrapolation, fit equal-weight polynomials in $`1/d`$ at each fixed lag. Resample the 48 independent blocks of 256 whole paths within each dimension 2,000 times. The bracket is the percentile 95% interval for the **linear** intercept using $`d\ge32`$. The adjacent columns show sensitivity to curvature and cutoff.

| lag | linear $`K`$, $`d\ge32`$ | quadratic $`K`$, $`d\ge16`$ | linear $`K`$, $`d\ge48`$ | quadratic sixth ratio, $`d\ge16`$ |
|---:|---:|---:|---:|---:|
| .5 | 3.0007 [2.9992, 3.0022] | 2.9992 | 2.9998 | 14.9953 |
| 1 | 3.0026 [2.9998, 3.0052] | 3.0002 | 3.0001 | 15.0119 |
| 2 | 3.0078 [3.0025, 3.0136] | 3.0026 | 3.0056 | 15.0526 |
| 4 | 3.0119 [3.0034, 3.0201] | 2.9917 | 3.0061 | 14.8001 |
| 8 | 3.0177 [3.0032, 3.0319] | 2.9998 | 3.0152 | 15.0225 |

The linear intervals miss 3 at the last three lags. Systematic variation with fit form can exceed the sampling errors. For example even a pure $`1/d`$ term in relative radial variance would yield curvature in $`K_d`$ through the exact angular factor. These data check the trend towards Gaussian ratios. They do not measure the infinite-time plateau. In particular the measured MSD at lag 8 is still well below the plateau.

**Diagnostics.** The first-flight no-hit probability is $`\exp(-\rho V_{d-1}t)`$ from the newly swept volume. At stationarity the mean collision count is $`\rho V_{d-1}t`$. To see this, the exposed surface intensity is $`\rho d V_d e^{-\rho V_d}`$ by Poisson vacancy, the free-volume fraction is $`e^{-\rho V_d}`$, and the incoming unit-velocity flux per unit surface is $`V_{d-1}/(d V_d)`$. The vacancy-conditioned origin is the spatially typical free point by translation invariance. Uniform free phase volume is invariant under specular dynamics. The same flux argument can first be applied in a large torus with volume weighting and then the torus enlarged at fixed time.

The largest standardized deviations over the grid are 3.70 or less for the mean count and 0.99 or less for no hits (binomial SE plus one count divided by sample size for the latter). Paired discrepancies between direct and angular moments through order six are at most 3.50 block SEs. Independently sampling the entire Poisson shell $`1<|a|\le1+1/\sqrt8`$ for 4,096 paths at $`d=8,\tau=1`$ gives differences of 0.56, 0.66 and −0.44 combined SEs for $`Y,Y^2`$ and hit count. The shell contains every possible collision by the speed bound. Detailed values for every dimension and lag are in [output.txt](output.txt).

## 6. Reproduction

Run `python3 -IB check.py` in this folder to use [blocks.dat](blocks.dat), evaluate (3), simulate the independent shell control and reproduce all estimates. Columns are dimension, block, paths, scaled lag, block means of powers 1–4 of $`Y`$, powers 2, 4, 6 of $`X`$, collisions, recollisions, and no-hit indicator. To regenerate the tube data in a **working copy**, use `bash reproduce.sh`. It compiles [gas.cpp](gas.cpp) and [pack.py](pack.py) assembles the output. Independent seeds are given in the generator. Compiler math and standard-library normal generators can change individual long paths, so cross-platform comparisons should be statistical.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
