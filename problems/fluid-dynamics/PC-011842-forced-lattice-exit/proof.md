# No perpetual resolved vortex lattice under Gaussian shell forcing, even at energy balance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## What is counted as survival

The finite-time classification in [Amette Estrada et al., Sec. V B and Fig. 5](https://arxiv.org/pdf/2510.06374#page=6) uses continued visibility of the ordered vortices, allowing rigid translations. No numerical visibility threshold is specified. Here is a result uniform in the choice of **any fixed positive** threshold, including tests invariant under amplitude rescaling.

Work on a fixed periodic cell, in the zero-mean solenoidal velocity space, with positive viscosity, finite rotation, zero drag and a nonzero additive white Gaussian force in the stated finite shell. Let $P$ retain modes strictly below the forcing shell. It includes the box-scale triangular lattice modes. Use volume-normalized $L^2$ norms. Let $A$ be the set classified as an intact lattice, allowing any translation. The theorem applies if **either** of the following necessary conditions for detection holds, with arbitrarily small $a>0$.

* A resolved signature has nonvanishing strength, $\|u\|\ge a$. This includes a positive threshold on the circulation tested against a smooth core template, on filtered vertical vorticity, or on resolved energy. For a fixed Fourier resolution all continuous detectors that reject a neighbourhood of rest qualify.
* The large-scale component has nonvanishing contrast, $\|Pu\|\ge a\|u\|$, for nonzero fields. For instance, normalized correlation at least $a$ with some translate of a unit template supported below the shell implies this by Cauchy-Schwarz. One can also measure relative to vertically averaged horizontal energy if at least one forced direction has nonzero vertically averaged horizontal component. Use that component in the denominator in the pulse argument below.

In fact it suffices that $A$ miss a ball about zero **or a ball about any one field in the forcing range**. The second formulation permits a visual rejection of a pure forced small-scale shear without choosing a specific low-mode cutoff. With the usual full shell this includes a transverse sinusoid of horizontal wavenumber $20/L_0$, with no vertical dependence. It fits $L_x=\pi L_0$ and has bands rather than the two separated cores. No assumption of full shell rank is used for the first two tests with total velocity.

## Theorem

For each energy-preserving Fourier Galerkin truncation retaining the shell, the lifetime until loss of the lattice has an exponential tail. More precisely there exist $D,a_0>0$ and $0<\delta<1$ such that
$$
 \Pr(\text{intact through }nD)\le(1+a_0\|u_0\|^2)(1-\delta)^n .
$$
It suffices to check at the block endpoints. The bound can be made independent of truncation for the stated $L^2$ exclusion balls. There is no invariant probability supported on intact lattices. The same proof works for global strong solutions, and for energy solutions with the conditional and shifted pathwise energy inequalities specified below. No uniqueness of a three-dimensional weak flow is needed for the estimate.

### Two block estimates

Write $du=[-\nu Au-Cu-B(u,u)]dt+Q\,dW$ with $A$ here denoting the Stokes operator, $C$ the skew projected Coriolis term, and $B$ projected advection. $W$ is finite-dimensional standard Brownian motion. Put $X=\|u\|^2$, $\lambda_1$ the lowest nonzero Stokes eigenvalue and $\eta=2\nu\lambda_1$. Energy cancellation, Poincaré and the Itô correction give, conditionally at the start of any block,
$$
 {\mathbb E}(X_D\mid\mathcal F_0)\le q X_0+b,\qquad
 q=e^{-\eta D},\quad b=\operatorname{tr}(QQ^*)/\eta.
$$
This estimate holds for every $D$. First choose $R=8(1+b)$, then take $D$ large enough that $q\le1/2$. We can increase $D$ without changing $R$.

For $X_0\le R$, the chance of being outside the intact set at time $D$ is bounded below by a common $p>0$. Here are details addressing both small forcing and its distributional time derivative. Write $z(t)=Q(W(t)-W(0))$, $v=u-z$. The equation for $v$ is an ordinary time integral with drift evaluated at $v+z$. Testing with $v$ eliminates $B(v,v)$ and $B(z,v)$. For $\|z\|_{H^s}\le e$ with $s>7/2$, the remaining terms are bounded in absolute value by
$$
 C_1 e\|v\|^2+C_2(e+e^2)\|v\|.
$$
Indeed the mixed term is bounded by $\|\nabla z\|_\infty\|v\|^2$, and $Az,Cz,B(z,z)$ have the indicated bounds in $L^2$. All constants are independent of projection dimension. For $e$ sufficiently small, absorbing the linear term gives
$$
 \frac{d}{dt}\|v\|^2\le-\nu\lambda_1\|v\|^2+C_3 e^2 .
$$
Consequently an initial interval of length $D_1$ with the Brownian input in a sufficiently small uniform tube about zero drives $u$ arbitrarily close to rest. First set the tolerance, then $e$, then $D_1$. A further quiet interval of any prescribed finite duration can be included. This already covers the first test and also time-persistent losses of any fixed minimum duration.

For the second test choose a unit $h$ in the range of $Q$, so $Ph=0$. End the quiet interval with a short interval of length $\ell$ on which the **new** Brownian input stays within $e$ in $H^s$ of $th/\ell$, $0\le t\le\ell$. Apply the same shifted equation with $z$ reset to zero at the start of this interval. Now $z$ is uniformly bounded by $\|h\|_{H^s}+1$. Hence
$$
 \|v(\ell)\|^2\le e^{C_4\ell}\big(\|u(D_1)\|^2+C_4\ell\big).
$$
There is no $1/\ell$ term. Choosing the quiet endpoint sufficiently small and the pulse sufficiently short puts $u(D_1+\ell)$ in any fixed ball about $h$. In a ball of radius $r< a/(1+a)$ one has $\|Pu\|\le r<a(1-r)\le a\|u\|$. For the alternative denominator $H u$ use $r<a\|Hh\|/(1+a)$ for the orthogonal projection $H$. A different prescribed amplitude works by rescaling $h$.

Both events have positive probability independently of the starting state. For example lift the finitely many linear segments to the driving space and use full support of Brownian paths starting at zero, or positive Gaussian endpoint probabilities and small bridge fluctuations on a finite subdivision. This is a sufficient event, however rare. Take $D=D_1+\ell$ with $D_1$ enlarged as necessary. Any prescribed sampling cadence can be accommodated by increasing the quiet length to make $D$ an integer multiple.

### From positive probability to a finite mean

A uniform return estimate is needed since conditional energy among survivors could grow. Use $V=1+a_0X$, $a_0=p/[2(1+b)]$. Let $S$ mean that the endpoint is still classified as intact. On $X\le R$,
$$
 \mathbb E[\mathbf1_S V_D\mid\mathcal F_0]\le 1-p+a_0(qX+b)\le V-p/2.
$$
On $X>R$ the decrease is at least $a_0[(1-q)X-b]$. Its ratio to $V$ increases with $X$. Thus in both regions the conditional expectation is at most $(1-\delta)V$, where
$$
 \delta=\frac{\min\{p/2,\ a_0[(1-q)R-b]\}}{1+a_0R}>0 .
$$
Iteration proves the bound and gives mean lifetime at most $DV(X_0)/\delta$. For stationary data even without a moment bound, integrate the minimum of one and the probability bound and use dominated convergence. An invariant law supported on the intact set would give probability one for simultaneous membership at every finite list of block times.

### Scope

These are pointwise statements for every finite Rossby number with finite rotation, finite positive box dimensions and finite positive viscosity, irrespective of mean flux balance. They rule out a zero-measure exceptional set of **perpetually surviving** resolved lattices. An invariant turbulent ensemble may show recurrent transient or frequently regenerated order. A snapshot at a late time alone is a different observable from survival. The estimate is not uniform as viscosity vanishes or the box degenerates and does not predict a practical crossover time.

The primary setting is the continuous-time system underlying a spectral simulation. For the continuum extension the needed hypotheses are the conditional energy inequality giving the first block estimate and the pathwise energy inequality for $u-z$ on deterministic subintervals with initial value there, in integrated Gronwall form. Smooth solutions obey both and the proof gives the bound for each Galerkin system directly. If using a weak formulation with exceptional start times one must take admissible block times. We do not assert three-dimensional regularity. A purely topological detector that counts arbitrarily faint remnants while ignoring all other scales and has no open failure neighbourhood of the indicated kind is outside the result.

The program checks the drift inequalities in exact arithmetic and the example shell polarization. The probability estimate is analytic.
