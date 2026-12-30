# PC-15038 · A mixed-basis cutoff audit of slab-wedge entropies and their extrapolation ambiguity

**Partial result.** Finite-basis entropy calculation and cutoff sensitivity only. The internal-cap amplitude, additivity, continuum coefficient and full asymptotic law are not proved.

The review identified a previous-octave comparison and overstated edge and fixed-x agreement. I replace them with a three-basis calculation and two explicit extrapolation families. The claimed universal agreement and exact asymptotics are withdrawn.

## Retained reduction at finite cutoff

Use the conformally coupled scalar, angular harmonics, mixed Dirichlet and Neumann radial representation and slab wedge of the archived [basis implementation](verify_all.py), with $H=1$. The covariance choice is either Sorkin–Johnston (SJ) or Bunch–Davies (BD). Within each angular sector form the singular system of the cross-commutator and keep paired modes above cutoff $\lambda$. In the paired canonical coordinates take the two real symmetric covariance blocks $M_S,M_C$ in vacuum-unit normalization. The squared symplectic eigenvalues are eigenvalues of $M_S^{1/2}M_C M_S^{1/2}/4$. Indeed squaring the symplectic matrix times the block-diagonal covariance gives negative products in opposite orders, each similar on positive support to the displayed symmetric product. For each positive symplectic eigenvalue $\nu$, the oscillator occupation is $\nu-1/2$. Summing $(n+1)\log(n+1)-n\log n$ and weighting the angular sectors by $2\ell+1$ gives the finite entropy. The solver clips sub-vacuum values to one half. This is a numerical prescription, not a positivity proof for the infinite truncation.

## Two distinct limits

For each $T$ use the archived adaptive dimension prescription of _worker_ell_sweep and multiply its final dimension by 1, 1.35 or 1.70, rounding up. Recompute all Gram matrices, both covariance projections and all four cutoffs within the same enlarged system. The angular cap and skip heuristic remain in force. The archived analytic quadrature is used only to define comparison values. In particular its sum of a horizon term, an echo and an internal cap for SJ is a semiclassical hypothesis. I have no proof of the geometric-mean prescription or of additivity. The edge comparison .364 versus .383 at $T=.40$ differs by about five percent, and .0407 versus .0308 at fixed $x=.41,T=1$ is not equality.

Set $y(\lambda)=\lambda S(\lambda)$ and $s(\lambda)=[y(\lambda)-y(2\lambda)]/\log 2$. If $y=C\log(1/\lambda)+D+E\lambda^p+o(\lambda^p)$ then $s=C+E(1-2^p)\lambda^p/\log 2+o(\lambda^p)$. Thus the two-point intercept is $(2^p s(\lambda)-s(2\lambda))/(2^p-1)$. We also regress the three slopes on $1,\lambda^p$. Neither correction exponent is assumed exact. Use cutoffs .032, .016, .008, .004 for the first two temperatures and .048, .024, .012, .006 for the third. These are the finest-basis two-point results.

| T | state | candidate | linear in cutoff | linear in square root |
|---:|---|---:|---:|---:|
|.3|SJ|.03289|.03035|.01182|
|.3|BD|.02057|.01750|.01576|
|1.0|SJ|.07762|.08094|.07508|
|1.0|BD|.01641|.01805|.01755|
|1.2|SJ|.15578|.15964|.14156|
|1.2|BD|.01526|.01682|.01658|

At 1.2 the successive last BD slopes are .02268, .01808, .01699. At 1.0 the corresponding 1.35 and 1.70 values are .01907 and .01840. At .3 even changing the number of slopes in the square-root fit can switch the sign of the extrapolated SJ intercept. Such a negative intercept signals model sensitivity, not a negative entropy. The previous claim of agreement to .0026 used the wrong octave. The drift means I cannot certify basis convergence at all cutoffs or distinguish the proposed coefficients from alternatives. The full [arrays](audit.txt) allow comparisons without selecting an octave after seeing its agreement.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015038/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14290#issuecomment-8211262111) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/045e3eb20c945e80df72ed7a7bf586e7ed5c1b2a/problems/gravitation/PC-015038-desitter-slab-sj-entropy) · [Sources and checks](README.md)
