# Recovering the differential CMB rotation with an unknown cross-epoch spectrum

[PC-13788 · Isotropic CMB birefringence at recombination and reionization](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13788) · Partial result

## Separating the calibration axis

Use the sign convention of the question, $E+iB\mapsto e^{2i\theta}(E+iB)$. For several bands form
$$Z=C^{EE}-C^{BB}+2iC^{EB}.$$
Set $A,B$ to the intrinsic recombination and reionization $EE-BB$ templates, respectively, and $C$ to the real cross-epoch $EE-BB$ spectrum. Take all intrinsic EB terms zero. Multiplying out the rotated two-epoch covariance in the map model of Sherwin and Namikawa gives
$$Z=e^{i\phi}\{r+i d\sin(2\delta)\},\quad r=(A+B)\cos(2\delta)+2C,\quad d=A-B,$$
where $\phi=2(\beta_{\rm rec}+\beta_{\rm reio}+2\alpha)$ and $\delta=\beta_{\rm rec}-\beta_{\rm reio}$. Thus the cross term can be arbitrary band by band in the real quadrature.

Choose real weights $w$ with $w^Td=0$ and a justified sign $w^Tr>0$. For example, if $d$ changes sign between bands, choose nonnegative weights and check the sign from a lower bound on the cross power. With $u=d/\|d\|^2$,
$$\widehat\phi=\arg(w^TZ),\qquad \delta=\tfrac12\arcsin\{\Im(e^{-i\widehat\phi}u^TZ)\}.$$
This is exact in the population on $|\delta|<\pi/4$. Without the sign information the axis is unoriented. Without a transverse real component the procedure is singular. Additional transverse projections must be collinear over the reals, giving a model check.

## A finite-error test

Let measured powers be $Z+e$, with $|w^Te|\le a<m\le w^Tr$, $|u^Te|\le b$, $|u^Tr|\le L$. The axis error is at most $h=\arcsin(a/m)$ by tangent geometry. The recovered sine differs by at most
$$D=b+L\sin h+1-\cos h.$$
Hence if both sine values have absolute value at most $q<1$, angle error is at most $D/(2\sqrt{1-q^2})$ radians. A sign certificate requires the measured sine to exceed $D$ in magnitude. The 0.1 degree criterion is obtained by comparing the bound with $\pi/1800$. For a probabilistic statement one must calibrate **joint** projection errors including sample variance, noise, foregrounds and any uncertainty in $d$. A 68% simultaneous event would yield 68% coverage, not necessarily a Gaussian standard deviation.

The example picks $w$ and $u$ in advance, uses arbitrary calibration and a nonzero signed cross power, and tests both signs. Treating detector-dependent rotations as a common angle would invalidate the first equation.

## Scope

This gives an inference test and a synthetic validation. It requires parity-even intrinsic correlations, a known difference template and a common instrumental angle. It supplies no measured sky value or empirical 1-sigma error.

## Sources

- [Sherwin and Namikawa, Cosmic birefringence tomography and calibration independence, Eqs. 3–6](https://arxiv.org/abs/2108.09287)
