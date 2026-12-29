# PC-11842 · Uniform exit from a continuously visible vortex lattice on compact rotating scans

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11842) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12108#issuecomment-8175700123) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/d386d90666b6cb6cb62274289ea9dbb0f86152f4/problems/fluid-dynamics/PC-011842-forced-lattice-exit)

## What is counted as survival

The finite-time classification in [Amette Estrada et al., Sec. V B and Fig. 5](https://arxiv.org/pdf/2510.06374#page=6) uses continued visibility of the ordered vortices, allowing rigid translations. No numerical visibility threshold is specified. Here is a result valid for **each fixed positive** threshold, including tests invariant under amplitude rescaling.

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

### Uniformity on a compact scan

Keep the horizontal dimensions, injection rate $\epsilon>0$ and viscosity fixed as in Sections II and V, or let them range between fixed positive bounds. Consider any compact subset of $(0,\infty)^2$ for $(Ro,\lambda_\parallel)$. Use the volume-normalized energy convention, so $\mathrm{tr}(QQ^*)=2\epsilon$. Use one common absolute or total-relative threshold bounded below by $a>0$. Initial energies must be uniformly bounded, or uniformly bounded in mean. Then $D,p,a_0,\delta$ can be chosen **simultaneously**. In particular no curve approached within such a compact set can produce divergent mean uninterrupted lifetime.

Indeed the periods stay bounded above and below, so $\lambda_1$ has a positive lower bound and rotation is bounded by the Rossby relation. Use the smallest dissipation and largest injection bounds in $q,b,R$. All shell indices belong to a common finite box of integer triples because $|k|\le22/L_0$ and the periods are bounded. Work in a volume-orthonormal real basis of these modes with at most $m$ entries, padding by zeros. Factor the covariance with a square root and use $m$ standard Brownian coordinates. The largest singular value $\sigma$ obeys

$$
 \sqrt{2\epsilon_{\min}/m}\le\sigma\le\sqrt{2\epsilon_{\max}}.
$$

This holds with arbitrary rank changes. The lift of some unit shell direction $h$ thus has bounded length $1/\sigma$, using a right singular vector. No lower bound on the smallest nonzero singular value is needed. Since the frequencies and their number are bounded, all shell $H^s$ and gradient bounds used above are uniform, as are the constants in the two shifted energy estimates. A Euclidean driving-path tube of a common radius therefore suffices. For relative contrast choose the same target radius $r<a/(1+a)$, then a common pulse length, quiet tolerance and quiet length in the indicated estimates.

For a quantitative positivity argument let $p_0(t,\rho)$ be the probability of a standard $m$-Brownian path staying within norm $\rho$ of zero on $[0,t]$. It is positive by independent scalar confinement. For the pulse, translating the tube by a linear path ending at $w$ costs at most a factor $\exp(-|w|^2/(2\ell))$ in the lower bound, by the Gaussian shift formula and symmetry of the centered tube (average the two opposite linear exponentials). Thus the two independent interval events have probability at least

$$
p_0(D_1,\rho)\ p_0(\ell,\rho)\ \exp[-m/(4\epsilon_{\min}\ell)]>0 .
$$

Use any smaller common $p$ in the drift argument. For absolute detection a quiet block alone suffices. The proof allows discontinuous covariance changes at shell crossings. For the optional projected denominator the same conclusion requires some unit forcing input with projected output uniformly bounded away from zero. Uniformity for arbitrary prescribed exclusion balls would also require uniformly bounded lifts and positive radii. Neither extra condition is used for total contrast.

### Provenance

The quiet return step follows the small-noise accessibility argument of E and Mattingly (2001), Lemma 3.1, used by [Hairer and Mattingly, proof of Corollary 4.2](https://arxiv.org/pdf/math/0406087#page=15). [Romito](https://arxiv.org/abs/math/0210082) develops irreducibility and ergodicity for 3D Galerkin Navier–Stokes under hypotheses on the forced modes. I use neither a determining set nor uniqueness of an invariant law. The additions here are the pulse for relative lattice contrast, the killed energy estimate and its uniformity through changes of shell membership in the rotating scan.

### Scope

The pointwise bounds hold at every finite Rossby number with finite rotation, finite positive box dimensions and finite positive viscosity, irrespective of mean flux balance. They rule out a zero-measure exceptional set of **perpetually surviving** resolved lattices. An invariant turbulent ensemble may show recurrent transient or frequently regenerated order. A snapshot at a late time alone is a different observable from survival. The estimate is not uniform as viscosity vanishes or the box degenerates and does not predict a practical crossover time.

The primary setting is the continuous-time system underlying a spectral simulation. For the continuum extension the needed hypotheses are the conditional energy inequality giving the first block estimate and the pathwise energy inequality for $u-z$ on deterministic subintervals with initial value there, in integrated Gronwall form. Smooth solutions obey both and the proof gives the bound for each Galerkin system directly. If using a weak formulation with exceptional start times one must take admissible block times. We do not assert three-dimensional regularity. A purely topological detector that counts arbitrarily faint remnants while ignoring all other scales and has no open failure neighbourhood of the indicated kind is outside the result.

The program checks the drift inequalities in exact arithmetic and the example shell polarization. The probability estimate is analytic.


## Scope of the conclusion

This rules out a divergence on interior curves for fixed positive absolute or total-relative visibility thresholds. It leaves renewed order, singular limits, and continuum solutions lacking the specified energy inequalities open.

[Sources and reproduction](README.md)
