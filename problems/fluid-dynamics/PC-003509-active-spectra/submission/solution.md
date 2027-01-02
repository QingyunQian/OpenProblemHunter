# How the source of orientational fluctuations and the flow geometry select two different velocity spectra

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result

For [PC-3509](https://openrsi.foundation/openrsi-physics/commons/p/PC-003509/) a sufficient pair of mechanisms is **finite domains and persistent alignment torques in a substrate-damped sheet**, and **relaxing orientational fluctuations driving confined viscous flow**. Both drive flow by a stress divergence. In the first case stress fluctuations have stronger small-scale suppression. In the second case rapidly renewed forcing is integrated over one diffusive relaxation time, giving a shallower spectrum. This construction is an alternative to inferring a cascade solely from a slope.

|System and fit interval|Published decay exponent|Predicted decay exponent|
|---|---:|---:|
|MDCK, $0.2<q/q_c<0.4$|4.55 ± 0.17|4.482|
|MDCK, $0.6<q/q_c<0.8$|same reported scaling|4.542|
|Confined swarm, $2\pi/126$ to $2\pi/10$ in inverse micrometers|3 ± 0.4648|2.921|

These are finite-band predictions for $E\propto q^{-\beta}$. The experimental numbers are published summaries [1,2]. The two rows for the sheet use the same parameters and refer to the same experimental scaling estimate. No independent errors for the two intervals are assumed. I use one measured length in the sheet calibration, a specified relative strength for its two stress sources, and the published dimensions for the chamber. I did not have the raw velocity movies. The tests are at the level of spectra and their ranges.

## 1. Source and transfer function

Use transverse in-plane flow. At wavevector $\mathbf q$ write $q=|\mathbf q|$, $\hat n=\mathbf q/q$ and $\hat t\perp\hat n$. The active stress can contain $\zeta Q$ from a symmetric traceless alignment tensor and a term proportional to $pp^T-I|p|^2/2$ from local polar order. Only the shear component $s=\hat t^T\sigma^a\hat n$ drives solenoidal flow. Its transverse force is $iqs$. An isotropic pair of uncorrelated traceless components of equal spectral density gives the same shear spectrum $C_s(q)$ at all angles, since projection rotates the components through twice the angle.

If the mobility per unit transverse force is $G$, the equal-time shell spectrum is

$$
 E(q)={\rm const}\ q^3 |G(q)|^2 C_s(q).
$$

Here the factor $q$ in addition to the two gradients in the power comes from the two-dimensional annular measure. We use $\int E=\langle |v|^2\rangle/2$ and $\int q^2 E=\langle|\nabla\times v|^2\rangle/2$. The construction specifies second moments, sufficient for the observables in the question. The active forces supply the power. Multiplying the projected Stokes equation by the conjugate velocity accounts for this power exactly by viscous dissipation and, in the sheet, substrate work.

## 2. Substrate-damped sheet

In the overdamped limit solve $(\Gamma-\eta\Delta)v+\nabla p=\nabla\cdot\sigma^a$ with $\nabla\cdot v=0$. Use the minimal one-length closure $\mu^2=\Gamma/\eta$, with the same inverse length for screening of alignment. Take independent sources as follows.

* Domains of locally aligned stress have random orientation. For instance draw an isotropic Poisson line process with mean $\mu r$ cuts on a segment of length $r$. Give each cell of the tessellation an independent centered shear tensor. These domains need not coincide with individual biological cells. The shear covariance is proportional to the probability of no cut, $e^{-\mu r}$. Its two-dimensional transform is proportional to $(q^2+\mu^2)^{-3/2}$, by differentiating the Laplace integral of $J_0(qr)$ with respect to $\mu$.
* Alignment strains pinned by slowly varying local cues contribute a second tensor $Q_p$ satisfying $(\mu^2-\Delta)Q_p=\xi_p$. The cues are short-range correlated in space (white up to the cell cutoff), persistent compared with alignment relaxation. This is the stationary response of a screened elastic alignment field, so its power scales as $(q^2+\mu^2)^{-2}$. A finite persistence time much longer than the relaxation time gives the same limit. No polar–nematic cross spectrum is required.

Let $q_c=2\pi/l_c$ for cell size $l_c$, $x=q/q_c$, $g=\mu/q_c$ and $h=x^2+g^2$. Restrict the continuum prediction to $0<x\le1$. Combining these two sources with $G=(\Gamma+\eta q^2)^{-1}$ gives

$$
 E_e(x)\ \propto\ x^3 h^{-2}(h^{-3/2}+b h^{-2}),\qquad
 \beta_{\rm loc}=-3+\left(7+\frac b{\sqrt h+b}\right)\frac{x^2}{h}.
$$

The dimensionless $b$ is an amplitude ratio. The benchmark $b=1$ means comparable shear power at the one-cell cutoff. It is a modeling assumption. The powers in the formula follow from the two specified spatial mechanisms. They are fixed throughout both intervals. When $x\gg g$, domain boundaries give a fourth power and screened persistent torques give a fifth. Traction flattens the lower part, compensating for the growing fraction of domain power at larger $x$.

### Length calibration and band checks

Use the measured MDCK energy-to-enstrophy length $\xi_a\simeq 2l_c$ [1] to set the scale via

$$
 \sqrt{\frac{\int_0^1 x^2 E_e(x)\,dx}{\int_0^1 E_e(x)\,dx}}
 =\frac{l_c}{2\pi\xi_a}.
$$

This models the measured length as the continuum length below the cellular cutoff. For fixed $b\ge0$ the left side increases strictly with $g$. Indeed the derivative of $\log E_e$ with respect to $g^2$ is $-[7+b/(\sqrt h+b)]/(2h)$, strictly increasing in $x$. Its covariance with $x^2$ in the normalized energy measure is positive. For $b=1$ the inferred $g$ is about 0.055. The viscous sector with drag at most $1/16$ of viscous resistance begins at $4g\simeq0.219$ and extends to the cutoff. This conventional marker lies close to the first fitted edge 0.20. We retain the **full** traction factor even there. The experiment identifies two plateaus affected by particle image velocimetry [1]. The model describes the intrinsic spectral envelope and the comparison uses the two published unobscured windows separately.

Using 801 equally spaced log wavenumbers per interval, fit minus the ordinary regression slope of log power. For $b=1$ the maximum absolute log residuals are 0.020 and 0.0011 or less. Endpoint secants give 4.473 and 4.542. The overall range 4.05–4.55 across cell types in [1] can be explored by varying the relative persistent stress, holding the length at two cells and solving the moment equation anew.

|$b$|$g$|Lower band|Upper band|
|---:|---:|---:|---:|
|0|0.0414|3.846|3.975|
|0.1|0.0484|4.044|4.091|
|0.25|0.0515|4.215|4.225|
|0.5|0.0534|4.359|4.374|
|1|0.0548|4.482|4.542|
|2|0.0556|4.567|4.692|

At $b=1$ varying the length from 1.8 to 2.2 cells gives 4.417–4.531 and 4.531–4.551 at the two endpoints. These are sensitivity tests. Independent imaging of alignment or traction would be needed to infer $b$ for a specific new cell type. The loss of agreement in the domain-only case is useful since it singles out the additional source within this closure.

## 3. Fluctuating alignment in a confined suspension

Take the shear component of the orientational field to obey $\partial_t Q_s=D\Delta Q_s+\xi_s$ with short-correlated temporal forcing and a spatially white spectrum over the collective interval. Each nonzero mode has variance proportional to $\int_0^\infty e^{-2Dq^2t}\,dt=(2Dq^2)^{-1}$. The large-scale coherent component is excluded from this fluctuation model. Unlike the persistent drive in Section 2, this source renews within a relaxation time. Use a transverse active stress proportional to $Q_s$, approximately uniform through the gap $H$. For walls at $z=\pm H/2$,

$$
 \eta(q^2-\partial_z^2)v_t=iqs,\qquad
 v_t(z)=\frac{is}{\eta q}
 \left(1-\frac{\cosh(qz)}{\cosh(qH/2)}\right).
$$

This satisfies both no-slip conditions. It is an exact incompressible Stokes solution with zero vertical velocity for this transverse drive. Averaging the velocity over a centered optical slice of thickness $d$ gives

$$
 E_w(q)\ \propto\
 \frac{1}{q^3}\left[1-
 \frac{\sinh(qd/2)}{qd/2}\operatorname{sech}(qH/2)\right]^2 .
$$

The central plane corresponds to $d=0$ with the quotient set to one. At $qH\gg1$ the shell exponent is three. At small $qH$ the wall suppression makes this spectrum turn over. Extending the cubic law below the collective band would miss this effect.

In [2] the pure-sample spectrum in Fig. 8 uses $H=100$ micrometers. Table I gives $L_*=126\pm16$ micrometers. The comparison uses $a\simeq10$ micrometers for the small-scale cutoff as in that paper. The independent order-of-magnitude estimate of [2], $\phi\ell^2/a$ with $\phi=0.5$ and $\ell=50$ micrometers, gives $125$ micrometers. Thus the estimated collective interval $0.0503$–$0.6283$ in inverse micrometers agrees with the observed window $0.0499$–$0.6283$ at the stated precision. These cutoffs are physical inputs. The wall crossover $2/H=0.020$ is below it.

For the estimated interval the midplane slope is 2.922, and for the measured one 2.921. Taking the reported range of integral lengths gives slopes 2.894–2.945. A 25-micrometer slice at the nominal length gives 2.911. Retaining finite orientational correlation by replacing $q^2$ in the mode variance by $q^2+L_*^{-2}$ and using a 35-micrometer slice gives 2.895. The central-plane secant is 2.858, showing a measurable bend at the low end. These finite-band estimates are all within the published spread [2].

## 4. Independent checks and discriminating observations

[Continuum calculations](../spectra.py) use scalar quadrature and analytic wall mobility. [Separate tests](../mesh.py) integrate the sheet moments by elementary antiderivatives, bin the per-vector power of a finite two-dimensional Fourier lattice, and solve the wall boundary value problem by finite differences. At 1024 cells per side the two binned exponents are 4.482 and 4.542. At 1024 intervals across the channel the maximum relative spectral discrepancy from the continuum wall solution is below $10^{-6}$ on the fit grid.

The comparison predicts a testable change. At fixed orientational statistics and fixed physical fit window, reducing $H$ from 100 to 60 and then 30 micrometers gives slopes 2.685 and 1.937. If the integral scale changes, it must be measured separately to implement that test. In the sheet, measured velocity power divided by the transfer factor can distinguish the two exponents of the sources. Specifically the inferred $E_e h^2/x^3$ should be a positive combination of $h^{-3/2}$ and $h^{-2}$. A purely renewed diffusive source would give a different shape. The two-point velocity spectrum alone cannot identify a unique microscopic mechanism or establish a constant enstrophy flux. Testing the flux would require additional observables.

## Sources

1. [Energetics of mesoscale cell turbulence in two-dimensional monolayers](https://www.nature.com/articles/s42005-021-00530-6), Figs. 2–4, especially the text on the two scaling bands, energy/enstrophy and PIV plateaus.
2. Creppy et al., [Turbulence of swarming sperm](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.92.032722), [accessible article text](https://www.academia.edu/94661485/Turbulence_of_swarming_sperm), Tables I–II, Sec. III and Fig. 8, and the integral-scale estimate in the discussion.
3. [The interplay of polar and nematic order in active matter](https://iopscience.iop.org/article/10.1088/1751-8121/addb92) for the context, and [Epithelia Realize Nematopolar Topological Defect Structures](https://arxiv.org/abs/2606.19844) for related mixed order in epithelial systems.
