# Post-recombination α transfer and cosmic-variance projection in five bins

The numerical model fixes xₑ in every template. The density and expansion directions are phenomenological perturbations of the late-time model. The transfer identity allows more general histories through equation (4). The present calculation cannot infer the sign of the thermal response for a primordial α field.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9219#issuecomment-8107017407) identified the ionization-history dependence and suggested the Gaussian projection, reproduced with two quadratures here.

Take $`a=\delta\ln\alpha`$ relative to the laboratory, with masses, nuclear moments in magneton units and other couplings fixed. Frequencies are compared to the same laboratory clock and temperatures to fixed present units (equivalently divide by today's CMB temperature). Assume a passive scalar, geometric optics, no additional photon conversion, no Lyα pumping, $`T_s,T_g,T_\gamma\gg h\nu/k_B`$, local spin equilibrium and a narrow, optically thin line. The map is linear, the power quadratic. I also give the modification for finite optical depth.

## 1. Intrinsic response and line selection

Let $`x=\ln(1+z)`$, $`y=\ln(\nu_{\rm lab}/\nu_{\rm obs})`$ and $`\chi(x)`$ be the comoving distance. A prime on a light-cone field includes the spatial derivative along $`\chi(x)\hat n`$. Write $`T_*=h\nu/k_B`$, $`A`$ for the hyperfine Einstein coefficient and $`C_{10}`$ for the collision rate per atom. Define the contrast before radial remapping by

```math
X=\frac{C_{10}T_*}{A T_\gamma},\qquad
 T_s^{-1}=\frac{T_\gamma^{-1}+X T_g^{-1}}{1+X},\qquad
 B=e^{-x}\frac{3hc^3 n_{\rm HI}A}{32\pi k_B \nu^2 H}
                 \frac{X}{1+X}(1-R),\qquad R=\frac{T_\gamma}{T_g}.
 \tag{1}
```

The uniform-line-frequency optical depth is the coefficient of $`e^{-x}`$ with the last two factors replaced by $`1/T_s`$. This follows from the high-temperature hyperfine population difference and integrating the normalized profile with frequency derivative $`H\nu`$ in time.

The nonrelativistic scalings $`\delta\ln\nu=4a`$ and $`\delta\ln A=13a`$ follow from hyperfine energy scaling and $`A\propto\nu^3\alpha`$ in fixed mass units. At **fixed** $`x`$,

```math
\frac{\delta B}{\bar B}=
 5a+\delta\ln n_{\rm HI}-\delta\ln H+
 \frac{\delta\ln C_{10}-9a-\delta\ln T_\gamma}{1+\bar X}
 +\frac{\bar R}{1-\bar R}(\delta\ln T_g-\delta\ln T_\gamma).
 \tag{2}
```

Differentiate the product directly at a zero. For several collision partners, $`\delta\ln C_{10}`$ is their rate-weighted average of density, temperature and explicit coupling responses. For H-H spin exchange neglect hyperfine thresholds and relativistic corrections to the potentials. Atomic units give $`\kappa(a,T)=e^{-a}\kappa_0(Te^{-2a})`$, since area scales as $`\alpha^{-2}`$ and velocity in atomic units has scale $`\alpha`$. Hence $`\partial_a\ln\kappa=-1-2\partial_{\ln T}\ln\kappa_0`$. More precise scattering inputs can replace this approximation.

For a comoving atom the mismatch is $`\nu_{\rm lab}(e^{x-y}-e^{4a})`$ so its delta function contributes $`\delta(y-x+4a)/\nu`$ at resonance. This accounts for the profile power of $`\nu`$ in (1) and gives the radial Jacobian. With small fluctuations and a locally monotone mapping integrate $`B(x)\delta(y-x+4a)`$ over $`dx`$. At first order

```math
\delta T(y,\hat n)=\delta B(y,\hat n)+\partial_y[4\bar B(y)a(y,\hat n)] .
 \tag{3}
```

The gradient term is present even for a frozen spatial field. An ordinary redshift displacement $`u`$ defined by $`y=x+u-4a`$ gives $`-(\bar B u)'`$ in addition to any standard source or path corrections. Moving a first-order fluctuation to the shifted root is a second-order effect.

At finite optical depth use $`S=e^{-x}(T_s-T_\gamma)`$ and uniform-frequency depth $`\tau`$ as above. The observed contrast is $`S[1-\exp(-\tau/(1-4a'))]`$ at the shifted root. Thus take the fixed-$`x`$ variation of $`B=S(1-e^{-\tau})`$ and add $`4a\bar B'+4a'\bar S\bar\tau e^{-\bar\tau}`$. The total derivative in (3) is the thin limit.

## 2. Memory and angular covariance

For gas and ionization state $`q`$ obeying $`dq/dx=F(q,x,a)`$, linearization at fixed comoving position gives

```math
\delta q_a(x,\mathbf r)=
 U(x,x_0)\delta q_a(x_0,\mathbf r)+
 \int_{x_0}^{x} U(x,t) F_a(t)\,a(t,\mathbf r)\,dt,\qquad
 \partial_x U=F_q U,\quad U(t,t)=I ,
 \tag{4}
```

where $`x_0>x`$. Advection of perturbations is second order. For example $`x_e`$ contributes $`-\delta x_e/(1-\bar x_e)`$ to the neutral fraction response, and modifies Compton heating and electron collisions. Propagate recombination initial data if the field is active then.

The point $`(t,\chi(x)\hat n)`$ in (4) is generally **off** the observer's cone. Two fields can agree on the cone but have different histories along the same gas trajectory. An arbitrary cone correlation alone therefore need not fix the power. I close this by taking $`a(x,\mathbf r)=g(x)A_f(\mathbf r)`$ with known nonvanishing $`g`$ in the bins and initial data proportional to the same field. Equations (2) and (4) give $`\delta B_a=L_{\rm eff}(x)a`$ there, including memory.

For normalized windows $`W_i(y)`$ in observed log redshift, the scalar map is $`\int dx\,K_i(x)a(x,\hat n)`$ with

```math
K_i=W_i L_{\rm eff}-4W_i'\bar B .
 \tag{5}
```

A top hat of width $`\Delta`$ thus adds $`4[\bar B a]_{\rm low}^{\rm high}/\Delta`$, with both edges on the cone. For statistically isotropic maps denote the standard binned map by $`S_i`$ and put

```math
\mathcal C_\ell[X,Y]=2\pi\int_{-1}^1 d\mu\,P_\ell(\mu)
 \langle X(\hat n)Y(\hat n')\rangle,\qquad \mu=\hat n\cdot\hat n'.
```

Then

```math
\begin{aligned}
 C_\ell^{ij}={}&\mathcal C_\ell[S_i,S_j]+
 \int dx\,dx'\,K_i(x)K_j(x')\mathcal C_\ell[a_x,a_{x'}]\\
 &+\int dx\,\big(K_i(x)\mathcal C_\ell[a_x,S_j]+K_j(x)\mathcal C_\ell[S_i,a_x]\big).
 \end{aligned} \tag{6}
```

This uses the unequal-redshift $`\delta\alpha`$ two-point function divided by $`\bar\alpha^2`$ and cross functions divided by $`\bar\alpha`$. For homogeneous isotropic Fourier statistics define $`\mathcal P_{AB}=k^3P_{AB}/(2\pi^2)`$. Projecting the plane wave expansion gives

```math
C_\ell^{ij}=4\pi\int d\ln k\sum_{A,B}
      \mathcal P_{AB}(k)\,\Delta_{\ell A}^i(k)\Delta_{\ell B}^{j*}(k),
 \qquad \Delta_{\ell A_f}^i=\int dx\,K_i g j_\ell(k\chi).
 \tag{7}
```

Standard transfers may include radiation and relativistic effects. For known scale-dependent evolution propagate (4) mode by mode, using $`\delta B_a/A_f`$ in place of $`L_{\rm eff}g`$ and $`g(k,x)`$ in the edge term.

## 3. Tomography with identical input spectral shapes

Take a flat matter background $`H=H_m e^{3x/2}`$ down to observation for the distance, $`H_m=38`$ km/s/Mpc, $`\chi=2c(1-e^{-x/2})/H_m`$. Use $`T_\gamma=2.7255 e^x`$ K, $`n_{\rm HI}=1.90\,10^{-7}e^{3x}`$ cm$`^{-3}`$, frozen residual electrons $`x_e=2\,10^{-4}`$ for Compton heating, H-H collisions only and helium number ratio 0.08. Switch on a spatial field just after $`z=150`$ and freeze it thereafter through the windows ($`g=1`$). There is no recombination response. It may turn off after the windows to give the laboratory reference. Use $`\nu=1.42040575`$ GHz, $`A=2.85\,10^{-15}`$ s$`^{-1}`$ at background, and $`\kappa_0=3.1\,10^{-11}T^{0.357}\exp(-32/T)`$ in cm$`^3`$/s for $`T`$ in K.

Take the pressureless growing mode $`\delta_b=D d_f`$, $`D=61 e^{-x}`$, and $`\delta\ln T_g=U_a A_f+V d_f`$. Start at $`z=150`$ with $`T_g=T_\gamma`$, $`U_a=V=0`$. Put $`G=8\sigma_T a_{\rm rad} T_\gamma^4 x_e/[3m_ec H(1.08+x_e)]`$. Propagate

```math
\bar T_g'=\bar T_g[2+G(1-R)],\qquad
 U_a'=G R U_a+2G(1-R),\qquad V'=G R V-2D/3 .
```

These are adiabatic cooling, Compton exchange with $`\sigma_T\propto\alpha^2`$, and compression $`(2/3)\delta_b'`$ in log temperature. Ignore photon perturbations and retain the leading standard subhorizon velocity gradient. Setting $`b=0.357+32/\bar T_g`$, $`F_T=b/(1+X)+R/(1-R)`$, and using background coefficients gives

```math
\begin{aligned}
 L &=\bar B[5+(-10-2b)/(1+X)],\qquad M=\bar B F_T U_a,\qquad L_{\rm eff}=L+M,\\
 \Delta_{\ell d_f}^i
 &=\int dx\,W_i\bar B\left(
 [(1+1/(1+X))D+F_T V]j_\ell(k\chi)-D j_\ell''(k\chi)\right).
 \end{aligned} \tag{8}
```

The double prime acts on the Bessel argument, with sign from the Kaiser factor $`+\mu_k^2 D`$. The spatial change of intrinsic frequency has no $`H/k`$ velocity suppression so both terms of (3) are kept.

Take five top hats in $`y`$ of width 0.016 centered at observed redshifts $`45,55,65,75,85`$, and $`\ell=80,140,210,310`$. Set $`\mathcal P_{d_fd_f}=s^2 w`$, $`\mathcal P_{A_f A_f}=p^2 w`$, $`\mathcal P_{d_f A_f}=r s p w`$ with $`s=10^{-3}`$, $`p=10^{-5}`$, $`r=1/2`$. Use $`w=\exp[-\ln^2(k/0.018)/(2\cdot0.6^2)]`$ for $`0.006\le k\le0.050`$ in Mpc$`^{-1}`$ and zero outside. This band and amplitude keep perturbations small and the narrow-line approximation useful.

At the centers the explicit $`L/\bar B`$ goes from $`-5.030`$ to $`+1.025`$, crossing near the fourth bin. Thermal $`M/\bar B`$ stays negative, between $`-0.336`$ and $`-0.188`$. For $`\ell=140`$ the diagonal powers in units of $`10^{-8}`$ mK$`^2`$ are

| observed $`z`$ | standard | scalar auto | sum of cross terms |
|---:|---:|---:|---:|
|45|48.750|2.117|0.829|
|55|51.444|3.654|0.664|
|65|39.757|4.347|0.269|
|75|26.011|4.141|−0.080|
|85|15.514|3.413|−0.297|

Stack one upper triangle of the five-bin covariance at each multipole into 60 numbers. Compare against small shifts of four standard-only parameters, the log initial density power amplitude, tilt about $`0.018`$ Mpc$`^{-1}`$, $`\ln n_{\rm HI,0}`$, and $`\ln H_m`$. Hold the residual ionization and initial conditions fixed. Changes of the matter normalization or baryon fraction can involve a compensating change of the pressureless dark component. Recompute the gas history and distance for the expansion shift. If $`N`$ contains those four tangent columns, define an unweighted diagnostic fraction of any power template $`v`$ as

```math
\mathcal R(v)=\|(I-NN^+)v\|_2/\|v\|_2.
```

I obtain **0.29193** for the scalar auto and **0.42145** for its cross template. A large projected component would be missed by treating all of the new power as independently measurable.

These Euclidean fractions only diagnose linear dependence. For an ideal full-sky Gaussian comparison, take the standard-only five-bin covariance $C_\ell$ at each of the four sampled multipoles, factor it as $L_\ell L_\ell^T$ and stack the entries of
$$
 \sqrt{(2\ell+1)/2}\ L_\ell^{-1} A_\ell L_\ell^{-T}
$$
for every symmetric derivative matrix $A_\ell$. This gives the covariance metric because the Gaussian sample-covariance fluctuations obey $\operatorname{cov}(\widehat C_{ij},\widehat C_{kl})=(C_{ik}C_{jl}+C_{il}C_{jk})/(2\ell+1)$ by Wick contraction. In the whitened basis the off-diagonal entries count twice, compensating the factor two in the diagonal variances. A common amplitude of $C_\ell$ cancels from relative residuals. Project both the nuisance and signal matrices in these coordinates. The residual fractions become **0.41953** for auto and **0.67298** for cross ([metric.py](metric.py), [two resolutions](metric.txt)). They apply to the chosen fiducial model, without sky masks, bin noise or foregrounds. Neither fraction is a detection significance.

Split the scalar transfer into the direct $`W_i L`$, memory $`W_i M`$ and edge $`-4W_i'\bar B`$ terms. Form the three standard cross columns and six symmetric scalar product columns of (7), stripping constant power amplitudes. The matrix of these nine and four nuisance columns has extreme singular values **2.88226** and **0.00144406** after individual Euclidean normalization. Thus even the component shapes are linearly distinct at numerical resolution, though some combinations are poorly conditioned. This enlarged test allows independent coefficients for products that physically have linked amplitudes. The verification repeats the calculation at two quadrature orders and nuisance step sizes with relative column changes below $`2\,10^{-8}`$. It also differences a shifted resonance integral and the perturbed thermal solution against the analytic transfers.

At one bin and one multipole any nonzero power is degenerate with amplitude. More generally the nuisance projection is indistinguishable to first order, and a scalar transfer proportional to the density transfer for each $`k`$ across all bins and multipoles can be absorbed into a free density spectrum. The multibin results concern local, noiseless discrimination for the specified amplitude, tilt, abundance and expansion family. Arbitrary nuisance functions of scale or redshift, foreground cuts, uncertain gas physics and instrumental noise require a new projection or likelihood.

## Literature

[Uzan](https://arxiv.org/abs/1009.5514) and the [later review](https://arxiv.org/abs/2410.07281) motivate spatial correlators. [Khatri and Wandelt](https://arxiv.org/pdf/astro-ph/0701752) give atomic scalings. See also the [units comment](https://arxiv.org/abs/1004.2540) and [reply](https://arxiv.org/abs/1007.1963). The H-H fit is from [Kuhlen, Madau and Montgomery](https://doi.org/10.1086/500548). [Lewis and Challinor](https://arxiv.org/abs/astro-ph/0702600) develop the standard dark-ages angular treatment and [the cosmic-dawn calculation](https://arxiv.org/abs/2004.00013) studies uniform shifts. I include the spatial resonance term, history closure and covariance comparison needed for the fluctuating-field problem.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
