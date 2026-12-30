# PC-14722 · Conditional transport exponents in two static layered fields

**Partial result.** Only the two static one-dimensional unit-magnitude fields with prescribed isotropic reset clocks are treated. General turbulent scattering and its energy dependence remain open.

The matched fields complement the isotropic and numerical studies cited below. I explicitly separate the sensitivity identity from predictive model inputs and add a finite-band exclusion inequality.

## What can be inferred

Within the two static, one-dimensional layer families below, a small gyroradius alone does not enforce a common exponent. One needs the directional structure of the fluctuations *and* their scattering law. Here are explicit sufficient conditions, a way to test more general fields, and quantitative counterexamples to a universal law. They concern diffusion after velocity and spatial mixing, at fixed energy (negligible losses during measurement). Throughout,
\(D_\perp=(D_{xx}+D_{yy})/2\) relative to a mean along \(z\). Equivalently average over azimuths of the perpendicular anisotropy. For the second family the two transverse eigenvalues can differ markedly.

Take magnetostatic, solenoidal, constant-strength large-scale fluctuations with unit field \(b\), \(\langle b\rangle=m e_z,\ 0<m<1\), and statistically uniform initial phase. Use elastic isotropic resets of direction at rate \(\nu(E)\) for the small-scale scattering. This is a specified two-scale test-particle model. In particular it does not require that a single smooth Fourier mode itself scatter the particles. Define

\[
 D_0=v^2/(3\nu),\quad x=\nu/|\Omega|=r_g/\lambda,\qquad
 \epsilon=k\lambda,\quad \lambda=v/\nu,\quad r_g=v/|\Omega|,
 \qquad d=(x^2+m^2)/(1+x^2).
\]

Here \(k\) sets the inverse large scale and \(\Omega\) uses the total field strength. The mean-field gyroradius is \(r_g/m\). Use \(v\simeq c,\ |\Omega|\propto 1/E\). Put \(s=k r_j\), prime for \(d/ds\), and \(H=\langle |b'|^2\rangle\). The large scale can be random. For the proof use a periodic sample of arbitrary length with piecewise smooth continuous profiles. The bounds are uniform in the number of periods or random layers.

* **Z.** Transverse tilts vary **along** the mean, \(j=z,\ b_z=m\). The other two components have zero mean. In units of \(D_0\),
  \[
  D_\parallel/D_0=d+e_Z,\qquad D_\perp/D_0=\frac{x^2}{x^2+m^2},\qquad
  |e_Z|\le \frac{\epsilon^2 d^2 H}{5(x^2+m^2)} .
  \]
* **X.** The field lies **in** layers normal to \(j=x,\ b=(0,\sin\theta,\cos\theta)\), with the stipulated mean. In the same units
  \[
  D_\parallel/D_0=1,\quad D_\perp/D_0=\frac{x^2+(1-m^2)/2}{1+x^2}+e_X,\qquad
  |e_X|\le\frac{\epsilon^2(x^2+m^2)H}{10(1+x^2)^2}.
  \]

For example on successive random intervals of lengths between \(2\pi\) and \(4\pi\) in \(s\), advance a local phase \(p\) linearly by a full turn of either sign. In Z take \(b_x+i b_y=\sqrt{1-m^2}\exp(ip)\). In X take \(\theta=a\sin p\), \(J_0(a)=m\). Concatenating whole turns preserves the same mean, rms fluctuation \(\sqrt{1-m^2}\), and a bounded \(H\). Random, independent nonlattice lengths with a smooth density give decorrelation of phase by renewal on the layer scale. For periodic simulations use a long random sample and regard the box as the repeat unit. One can alternatively use an ensemble of single turns with uniform phase and smooth narrow frequency distribution around \(k\) supported away from zero. Its field covariance decays on dephasing, and the bounds hold after averaging with the appropriate squared frequencies. These are limiting forms of anisotropy with long correlations in the invariant directions. No fully three-dimensional cascade assumption is implicit.

### Energy dependence

To the displayed accuracy the two ratios are
\[
 R_Z=\frac{x^2(1+x^2)}{(x^2+m^2)^2},\qquad
 R_X=\frac{x^2+(1-m^2)/2}{1+x^2}.
\]
For Z multiply this expression by \(1/(1+e_Z/d)\), for X add \(e_X\). At fixed nonzero tilt and guide fraction, with \(k\lambda\ll1,\ x\ll m\) and \(x^2\ll1-m^2\), X has the **same leading scaling** as the parallel coefficient. Its limiting ratio is \((1-m^2)/2\). In Z the ratio instead scales as \(x^2/m^4\). Thus for \(\lambda\propto E^\delta\) the two leading exponents in Z are \(\delta\) and \(2-\delta\), and in X both are \(\delta\). This concerns power-law ranges or joint scale-separation limits, without taking a nonrelativistic \(E\to0\) limit. If \(x\) is constant both ratios are constant to the stated accuracy. The regime \(x\gg1\), if still at \(kr_g\ll1\), gives nearly isotropic transport in both. Outside such limits use the functions above. For example the leading logarithmic slopes of \(R\) are
\[
 2(1-\delta)\left[1+\frac{x^2}{1+x^2}-\frac{2x^2}{x^2+m^2}\right],
 \quad 2(1-\delta)\left[\frac{x^2}{x^2+(1-m^2)/2}-\frac{x^2}{1+x^2}\right].
\]
For \(\delta<1\), Z even turns over at \(x^2=m^2/(1-2m^2)\) if \(m^2<1/2\). The error bounds control ratios and hence secant slopes by endpoint bracketing. They do not by themselves bound derivatives of the errors. In particular, \(R>1\) for some strongly tilted Z fields is allowed. Perpendicular refers to the weak mean.

For an exact test beyond these examples, use the dimensionless backward transport operator \(T\) below. With a fixed normalized phase space measure let \(u_i=T^{-1}n_i,\ w_i=(T^*)^{-1}n_i\) on zero-mean functions. The fractional sensitivities
\[
 S_I=\frac{\sum_{i\in I}\langle w_i,(\partial_{\ln E} T)u_i\rangle}
 {\sum_{i\in I}\langle n_i,u_i\rangle},\qquad I=\{z\},\{x,y\}
\]
are computed directly from the streaming, scattering and rotation law. Differentiating \(T u_i=n_i\) gives \(\partial_{\ln E}\ln R=S_{\{z\}}-S_{\{x,y\}}\), assuming differentiability and mixing. Equal sensitivities merely rewrite the zero logarithmic derivative of the ratio. This requires the actual transport solutions and gives no independent criterion on turbulent statistics. This is usable for nonlayered fields as well by replacing the streaming term with the full directional derivative. A sufficient mechanism is energy-independent dimensionless transport after a common rescaling of lengths and times. An energy-dependent overall clock then changes both diffusion coefficients by the same factor. The gyroradius inequality alone enforces no such similarity.

## Kinetic proof and error control

Let \(n\) be the particle direction and \(P\) its uniform angular average. In units of \(1/\nu\) the negative backward generator is
\[
 T=I-P-\epsilon n_j\partial_s-x^{-1}(b\times n)\cdot\nabla_n.
\]
Either sense of rotation gives the same bounds. The invariant measure on the phase circle and sphere is uniform by incompressibility of the two transport terms and isotropic resetting. At finite nonzero \(x,\epsilon\) this compact state process mixes. For clarity, take sufficiently short flights so the change in direction during one is uniformly small. Given a reset, an interval of initial \(n_j\) around zero maps with Jacobian comparable to \(\epsilon\) times flight duration to an interval of displacement about zero. This follows from the short-time flow and bounded field derivative. Conditioning successive reset times to small windows around equally spaced times, the resulting positive transition densities on short intervals convolve to cover the phase circle in finitely many steps. A last independent reset followed by a short flight preserves a positive lower density on position and angle, by volume preservation. This gives a fixed-time minorization, with no uniform mixing-time claim. Thus on centered sources the time-integrated semigroup gives the inverse. Integrating stationary velocity autocorrelation, or integrating the double time integral for displacement variance, gives \(D_{ii}/D_0=3\langle n_i,T^{-1}n_i\rangle\).

Write \(W_b A=b\times A\), \(C=(I+W_b/x)^{-1}=(x^2 I+bb^t-x W_b)/(1+x^2)\). For a chosen \(i\), set
\[
 A=C(e_i+e_j h),\qquad h=(\langle C_{ji}\rangle-C_{ji})/C_{jj},\qquad
 \epsilon\phi'=h.
\]
Here \(C_{jj}\) is constant, so \(A_j=\langle C_{ji}\rangle\) is constant and \(\phi\) can be periodic with mean zero. Then
\[
 T(\phi+A\cdot n)=n_i-r,\qquad r=\epsilon n_j A'\cdot n,\qquad
 Pr=0,\quad \|r\|^2=\epsilon^2\langle |A'|^2\rangle/15.
\]
The last equality uses \(A'_j=0\) and the angular fourth moment. The adjoint construction reverses both streaming and rotation, producing \(\tilde A,\tilde r\). Since \(r\) has only degree two in angular harmonics, it is orthogonal to the adjoint trial function. For \(q=T^{-1}r\), skewness of transport gives
\(\|(I-P)q\|^2=\langle q,r\rangle\le\|(I-P)q\|\|r\|\).
Therefore
\[
 \left|D_{ii}/D_0-\langle A_i\rangle\right|
 =3|\langle\tilde r,q\rangle|
 \le \frac{\epsilon^2}{5}\sqrt{\langle |A'|^2\rangle\langle|\tilde A'|^2\rangle}.
\]
This step controls finite mean free paths, including the antisymmetric gyro response. Dropping that response before spatial averaging would change the answer.

For Z and a transverse source, \(A_z=0\) and \(A_\perp=(I+m W_{e_z}/x)^{-1}e_i\) within the transverse plane, constant. For the parallel source \(A_z=d\), and
\(A_\perp=-(I+m W_{e_z}/x)^{-1}d(b\times e_z)/x\),
so \(\langle |A'|^2\rangle=d^2H/(x^2+m^2)\).
For X, the constants \(A_x\) for sources \(x,y,z\) are respectively \(x^2/(1+x^2),xm/(1+x^2),0\). The tangential part is
\(A_{\rm tan}=(e_i)_{\rm tan}-A_x(b\times e_x)/x\).
The three mean diagonals are \(x^2/(1+x^2),1-m^2/(1+x^2),1\), with squared derivative means \(A_x^2 H/x^2\). Adjoint derivative norms coincide in both families. This proves the bounds.

## Independent numerical check

The verifier solves the unclosed kinetic equation for a single turn \(p=s\), using Fourier modes through \(|l|=10\) in space and spherical harmonics through degree 4 in velocity, comparing with 7 and 3. It projects streaming by angular quadrature, uses rotation generators and the Bessel expansion for the X field, and removes only the constant density null mode. No local diffusion tensor enters that solve. Four energies spanning a factor \(8^{3/2}\) have \(\delta=1/3,\ x_0=0.025,\ k\lambda_0=0.015\). Even \(kr_g/m\) is below 0.022. The secant differences of perpendicular and parallel exponents are

| \(m\) | Z | X |
|---|---:|---:|
|0.4|1.20512|0.01631|
|0.8|1.30746|0.05085|

The largest relative deviation from the analytic central values is below \(2.6\times 10^{-5}\). At \(m=0.4\) the extra Z checks at \(k\lambda=0.02\) give ratios 1.811, 1.486, 1.232 for \(x=0.6,1,1.6\). The sign change persists with small gyroradius. The computations illustrate the theorem. The error bound above is analytical and independent of the spectral truncation.

These examples concern a specified scattering operator and anisotropic synthetic fields. The turbulent spectrum, mean free path and direction statistics of a particular Galactic region have to be supplied to assign it a numerical exponent. Equal-scaling or unequal-scaling results from an isotropic spectrum cannot be transferred solely by matching the rms field and gyroradius.

## Finite-band exclusion without differentiating the errors

At two energies with $x_2>x_1>0$ define $A_i=x_i^2(1+x_i^2)/(x_i^2+m^2)^2$ and let $B_i<1$ bound $|e_{Z,i}/d_i|$. Then the logarithmic exponent difference over $E_2>E_1$ lies between
$$
 \frac{\ln(A_2/A_1)+\ln((1\mp B_1)/(1\pm B_2))}{\ln(E_2/E_1)}
$$
with the upper signs giving the lower endpoint. This follows by applying the two independent endpoint bounds before taking logarithms. In particular, equality of the two band exponents is excluded if $A_2/A_1>(1+B_2)/(1-B_1)$. For X use the analogous endpoint ratios of $R_X^{(0)}\pm |e_X|$ whenever their lower bounds are positive. These tests remain conditional on the scattering input and layer geometry.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014722/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14294#issuecomment-8211263235) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/0cfd3e433539f7319873fc04ca65d04228c08ad0/problems/plasma/PC-014722-transport-geometry) · [Sources and checks](README.md)
