# Two-cell entropy passage in a rigidly rotating oscillator family

In the rotating frame Z = exp(−it)z the velocity i(conj(P′/P)−Z) is orthogonal to the gradient of log|P|²−|Z|², giving a first integral off the nodes. General states require the time-dependent Born density as well as vorticity. The review finds 59–83% of initial entropy remaining on unit squares and 49–69% on side-two squares at the reported times.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9183#issuecomment-8106490619) corrects the two references. See [Lustosa, Pinto-Neto and Valentini](https://arxiv.org/abs/2205.13701) and [Underwood on vorticity and drift](https://arxiv.org/abs/1705.06757).

A vortex far from the occupied part of a cell boundary can have little effect. Even large currents along a boundary need not transfer much weight. I use the outward normal component, weighted by Born density. This gives a lower bound on the first relaxation time. For holomorphic oscillator superpositions the entire calculation of the bound can be done from the vortex positions and multiplicities, with no trajectory calculation. I also give a generalization with an additional potential-flow input.

## A crossing bound

Let $`b=|\Psi|^2`$ and $`\mu_t(dx)=b(x,t)dx`$, and write the initial ensemble as $`f\,d\mu_0`$ with $`f\ge0`$ of mean one. Use a flow defined almost everywhere, transporting $`\mu_0`$ to $`\mu_t`$. Write $`A`$ for a union of fixed cells, $`q_t=\mu_t(A)`$ and $`p_t`$ for its nonequilibrium probability. For a regular boundary the **outward** Born flux integrated up to $`t`$ is

```math
B_A(t)=\int_0^t\int_{\partial A} b(x,s)[v(x,s)\cdot n_A]_+\,dS\,ds .
```

The mass $`L`$ of Born trajectories initially in $`A`$ that are outside at $`t`$ satisfies

```math
\max(0,q_0-q_t)\le L\le\min(q_0,1-q_t,B_A(t)).
```

Indeed every such trajectory had to leave at least once. Integrating outward crossings counts them with multiplicity. Equivalently integrate the decrease of a smoothed indicator along paths, retaining only the positive loss, then take the boundary-layer limit by equivariance. This proof needs the normal current trace and no mass on the boundary. Isolated nodes of a smooth wave cause no divergent current since $`bv=\operatorname{Im}(\Psi^*\nabla\Psi)`$ in oscillator units.

For arbitrary $`f`$, retain $`q_0-L`$ Born mass from $`A`$ and import $`q_t-q_0+L`$ mass from its complement. To minimize $`p_t`$ for these masses take the lowest values of $`f`$ on each set. To maximize it take the highest. More explicitly integrate the increasing or decreasing rearrangements of $`f`$ on the two sets, with respect to their **unnormalized** Born measures, from zero to each stated mass. Optimize the sum over the displayed interval for $`L`$. The resulting interval for $`p_t`$ gives

```math
\overline H(t)\ \ge\ D_{\rm bin}(p_t\Vert q_t)\ \ge\
 \min_{p\ \mathrm{in\ interval}}D_{\rm bin}(p\Vert q_t)
```

by the log-sum inequality. The minimizer is $`q_t`$ clipped to the interval. Take the maximum over all tested cell unions. While that maximum stays above the prescribed fraction of $`\overline H(0)`$ no threshold crossing can occur. This is a bound on the **first** passage, with no monotonicity assumption. It can be weak for frequent recrossings.

A sharper multi-cell implementation follows from the same proof. Let $`T_{ij}`$ be Born mass starting in cell $`i`$ and ending in cell $`j`$. Its row and column sums are the two known Born histograms. For every tested union $`A`$ impose $`\sum_{i\in A,j\notin A}T_{ij}\le B_A(t)`$. For piecewise constant initial ratios $`f_i`$ minimize the convex relative entropy of $`\sum_i f_i T_{ij}`$ against the column sums over this polytope. It contains the true transport, so its minimum is a lower bound. At zero time including singleton cells forces $`T`$ diagonal and the bound equals the full initial entropy. This covers bulk or tail ensembles without a trajectory-dependent fitted timescale.

## Input from nodal vorticity

For isolated zeros $`z_j`$ of winding $`w_j`$, the vorticity of the guiding field is $`2\pi\sum_j w_j\delta_{z_j}`$. Its vortex field is

```math
V(z)=\sum_j w_j\frac{(-(y-y_j),x-x_j)}{|z-z_j|^2}.
```

For a general finite oscillator superposition the remainder has zero circulation on the punctured plane and is a gradient $`\nabla h`$. One can use the residual phase after removing the vortex factors, or solve

```math
\operatorname{div}(b\nabla h)=-\partial_t b-\operatorname{div}(b V).
```

Use the weak solution with finite weighted gradient norm and no added boundary sources. For isolated zeros of a finite polynomial times a Gaussian the gradient is unique in this class. For the difference $`u`$ of two solutions test the weighted homogeneous equation with a cutoff squared times $`u`$ truncated to $`[-K,K]`$. The boundary error is bounded by $`2K\|\nabla u\|_{L^2(b)}\|\nabla\mathrm{cutoff}\|_{L^2(b)}`$. The last norm goes to zero by Gaussian decay at infinity and at least quadratic vanishing of $`b`$ at the isolated zeros. Let $`K`$ increase to get zero gradient. Use $`v=V+\nabla h`$ in the flux. A bound using a separate error allowance for $`\int b|\partial_n h|`$ is also valid. Extended nodal lines or singular instants need their own phase or current treatment. Total winding alone does not specify a general guiding field.

In the following oscillator family there is **no** residual gradient. With $`z=x+iy`$ use

```math
\Psi(z,t)=\pi^{-1/2}e^{-|z|^2/2-it}P(e^{-it}z),
 \quad P(z)=\sum_{m=0}^{M-1}a_m z^m,\quad
 \sum m!|a_m|^2=1 .
```

Each monomial is an oscillator eigenmode. Factorization shows that $`v=V`$ exactly and the vortices rotate rigidly by $`t`$. Even the Born density follows from the roots by normalizing $`e^{-|z|^2}\prod_j|z-z_j(t)|^{2w_j}`$. Thus these predictions require only the initial vorticity measure, the specified family, ensemble and cells. In particular a full map of nodal positions contains information lost by counting vortices.

## Bulk test

Use two cells $`A=\{x>0\}`$ and its complement, with $`f=1+\epsilon({\bf1}_A-q_0)`$ and $`\epsilon=.95`$. Let the threshold be half the initial relative entropy. Since

```math
p_t=(1-\epsilon q_0)q_t+\epsilon(q_0-L),
```

the outward bound can be used directly. Set $`a_m=e^{i\theta_m}/\sqrt{M\,m!}`$ with two independently sampled phase sets per $`M`$. All masses are substantially in the bulk.

The implementation computes

```math
q_t=\tfrac12\sum_{m,n} a_m a_n^* e^{-i(m-n)t}
 \Gamma(1+(m+n)/2)\operatorname{sinc}((m-n)/2)
```

using normalized sinc. At $`x=0`$ the signed outward current is

```math
-\pi^{-1}e^{-y^2}\operatorname{Im}
 \left[\partial_x P(e^{-it}z)\,\overline{P(e^{-it}z)}\right].
```

This is the density-weighted vortex field with the denominators canceled. Split its real polynomial at its real zeros and integrate each positive lobe by incomplete gamma functions. To cover times between grid points, sum absolute values of the terms in $`q_t`$ times $`|m-n|`$ for a derivative bound $`C`$. For the positive flux rate a Lipschitz constant is

```math
L_B=\frac1\pi\sum_{m\ge1,n\ge0}m|a_ma_n||m-n|\Gamma((m+n)/2),
```

by integrating absolute monomials and using the Lipschitz property of the positive part. Over a step of length $`h`$ use midpoint flux times $`h`$ plus $`L_B h^2/4`$ as an upper bound. Use midpoint $`q`$ plus or minus $`Ch/2`$ and the cumulative outward bound to enclose $`p`$ from below. As long as its lower endpoint exceeds the upper endpoint for $`q`$, the smallest possible binary divergence on that rectangle uses precisely those two endpoints. Stop at the first interval failing the test. The theorem and time allowance are analytic. Polynomial roots and special functions are evaluated in floating point, so the decimals are numerical evaluations of a bound.

For the independent evolution, in rotating coordinates $`Z=e^{-it}z`$ solve

```math
\dot Z=i\left(\overline{P'(Z)/P(Z)}-Z\right).
```

The saved counts use 20000 independent starting positions per case from the conditional Born law on $`A`$. Draw the radius squared from an equal mixture of gamma laws with shapes $`m+1`$, angle uniform, reject outside $`A`$ and accept with probability $`|P|^2/(M\sum |a_m Z^m|^2)`$. Cauchy–Schwarz gives the envelope and the accepted density is the required conditional law. Estimate $`L=q_0`$ times the fraction outside at each output time. Equivariance supplies the complementary mass exactly, so no second simulation is needed.

| modes | $`q_0`$ | lower time, $`h=.002`$ | lower time, $`h=.001`$ | empirical first grid time | sampling bracket |
|---:|---:|---:|---:|---:|---|
|2|.2320|.652|.656|.86|.76–.98|
|2|.7082|.466|.469|.52|.38–.64|
|3|.7193|.650|.655|.96|.66–1.30|
|3|.7700|.342|.345|.36|.26–.46|
|5|.3434|.722|.731|.82|.74–.90|
|5|.4288|.714|.723|.84|.74–.94|
|7|.4002|.678|.694|.82|.70–.94|
|7|.4074|.472|.479|.52|.48–.56|

Grid outputs are spaced by .02 through 2.4. Brackets use Hoeffding with a union bound over all 960 conditional binomial estimates at family failure probability .01, propagating both endpoints through the binary divergence. They refer to the **grid** and sampling only. They do not enclose continuous crossing times or numerical integration bias. Fourth-order Runge–Kutta used maximum step $`.04/(1+|P'/P|^2)`$ and half that value on the same draws. No grid count changed. Maximum drift in the rotating invariant $`\log|P|^2-|Z|^2`$ was below $`4\times10^{-5}`$ over both resolutions.

The two three-mode cases have equal total winding but differ strongly both in the bound and in empirical passage time. The finer estimate in all eight cases is between about 68% and 96% of the observed grid passage time. This is evidence of useful magnitude on this ensemble. The lower bound also allows an infinite relaxation time and does not decide long-time mixing.

[check.py](check.py) uses [the coefficients](inputs.txt) and [trajectory counts](walk.txt), whose first column is maximum invariant drift and whose paired rows give the two resolutions. To repeat the trajectories run `python3 -IB generate.py` with a C++17 compiler named `g++`. The [driver](generate.py) compiles [the walker](walk.cpp) and regenerates both files. Random generators and floating point can vary across platforms.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
