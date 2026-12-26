# Stripe elasticity from a periodic Gross–Pitaevskii cell, and why an apparent sound velocity need not be a pole

A phase-locked stripe allows two distinct calculations. One is the long-wave response of the periodic orbit. The other is a fit to density and displacement oscillations over several drive periods. I get substantial apparent softening in the second calculation on one branch. The first calculation does **not** reproduce the reported pair of stable sounds and a 94% superfluid fraction on the branches tested. In particular one cannot use the static superfluid-smectic formula with a contrast-dependent density alone to interpret this experiment.

## Measured target and preparation

[Liebster et al., Eq. (2), Fig. 4 and Methods](https://arxiv.org/abs/2503.10519) report speeds in micrometres per millisecond of about 1.94, 1.50 longitudinally and 1.66 transversely, with inferred $`f_s\simeq.94`$, $`B/\rho_n\simeq3.3`$ in squared speed units. Increasing drive depth and contrast gives a decrease of the last quantity, with little change in the inferred fraction. I examine the contact GPE in the locally flat interior, without an added relaxation model. A constant part of $`V`$ is absorbed in the phase. This is also an exact translation-invariant setup for the bulk question. It excludes edges, heating, other transverse patterns and the eventual conversion of stripes into a square lattice. The bulk reduction assumes length scales short compared with changes of the background and long compared with the cell for the asymptotic calculation. I also compute the response at finite wave numbers without the latter assumption.

Use units of time $`1/M`$, length $`\sqrt{H/M}`$ and density $`n_0`$, with $`H=\hbar/m=1.628`$ square micrometres per millisecond for potassium-39 (rounded), $`M=g_0 n_0/\hbar`$ in radians per millisecond. The drive frequency is 440 Hz. Set the subharmonic period $`T=M/.22`$ in scaled units. Choose time origin at a reflection point, so $`g=1+\sigma r\cos(4\pi t/T)`$ where $`\sigma=\pm1`$ specifies whether the first contrast crest occurs at high or low interaction. These are **different** locked states for the same sine drive. A translation by half a stripe period reverses the first harmonic but does not interchange these locks.

## General long-wave theory

Let $`K`$ be the carrier wave number in scaled units, $`X=Kx`$, $`P=-i\partial_X`$. For mean density $`n`$ near 1, use the stationary value on a chosen smooth branch of periodic cells of


```math
\mathcal E(n,K,w)=\left\langle
 \Phi^*\left(\frac{K^2P^2}{2}+wKP-i\partial_t\right)\Phi
 +\frac{g(t)}2|\Phi|^4\right\rangle,\qquad
 \langle|\Phi|^2\rangle=n .
```


Brackets mean averages over $`2\pi`$ in $`X`$ and $`T`$ in time. Stationarity gives
$`i\partial_t\Phi=(K^2P^2/2+wKP+g|\Phi|^2-\nu)\Phi`$, with $`\nu=\mathcal E_n`$. Use a continuous choice of quasifrequency near the reference cell. This functional is an averaged action with reversed sign, not a thermodynamic minimum. Useful derivatives at fixed other parameters are $`\mathcal E_K=\langle K|P\Phi|^2+w\Phi^*P\Phi\rangle`$ and $`\mathcal E_w=\langle\Phi^* KP\Phi\rangle`$ by stationarity. At zero twist take a standing, reflection-symmetric cell. Define


```math
A=\mathcal E_{nn},\qquad C=K\mathcal E_{nK},\qquad
 B=K^2\mathcal E_{KK},\qquad \chi=-\mathcal E_{ww}
```


at $`n=1,w=0`$. Reflection implies no terms linear in $`w`$. The derivatives follow the *relaxed periodic branch*, not a frozen stripe or a family at fixed contrast.

Let $`\theta`$ and $`u`$ be slow changes of condensate phase and stripe displacement. The carrier coordinate becomes $`K(x-u)`$ and the field has factor $`e^{i\theta-i\nu_0 t}`$. To first order in gradients the local wave number changes by $`-Ku_x`$ and the relative twist is $`w=\theta_x-u_t`$: the kinetic cross term is $`\theta_x KP`$ and the moving-cell time term subtracts $`u_t KP`$. Quadratic corrections to $`w`$ drop out at zero internal momentum. A separate term $`n\theta_x^2/2`$ is essential for the uniform boost. Insert this cell into the GPE action and average. Eliminate the density deviation by its linear equation $`\delta n=(Cu_x-\theta_t)/A`$. The leading quadratic Lagrangian is


```math
\mathcal L_2=\frac{(\theta_t-Cu_x)^2}{2A}
 -\frac B2 u_x^2-\frac12\theta_x^2+
 \frac{\chi}{2}(u_t-\theta_x)^2 .
```


Constant and total derivative terms have been dropped, including the uniform prestress. Gradients of cell *parameters* such as $`n,K,w`$ carry a further slow derivative. Terms linear in these gradients at the background are total derivatives, and their quadratic terms in the phase and displacement fields have at least three derivatives. This is a modulation expansion assuming the remaining cell variables are nonresonant at zero Floquet frequency and follow a nonsingular local family. It can describe an unstable orbit for short times. The direct Bloch calculation below checks this reduction without eliminating those variables.

The averaged current is $`(1-\chi)\theta_x+\chi u_t`$. Thus $`1-\chi`$ is the pinned longitudinal phase stiffness in units of the density. It acts as a superfluid fraction only for a suitable stable response. A twist tangent to the layers does not couple to the cell momentum and has unit stiffness. The transverse **density** sound has squared speed $`A`$ in scaled units. The longitudinal phase and displacement give the determinant


```math
\left(s/A-1+\chi\right)
 \left(\chi s-B+C^2/A\right)-s(C/A+\chi)^2=0,\qquad s=c^2.
```


Consequently $`s_++s_-=A+B/\chi+2C`$ and $`s_+s_-=(1-\chi)(AB-C^2)/\chi`$. For $`C=0`$ one recovers the two-speed formula used in the experiment (compare [superfluid smectic hydrodynamics](https://arxiv.org/abs/2012.06569)). Keeping a strain-density coupling matters even for deciding what the velocity inversion measures. Equilibrium microscopic sound calculations such as [Blakie et al.](https://arxiv.org/abs/2306.04794) motivate comparing a derivative calculation with direct excitations.

## Implementing the periodic solution

Use modes $`e^{ijX}`$ for $`|j|\le J`$ and the full cubic convolution projected back, with no cyclic aliasing. Integrate the field $`b=e^{-i\nu t}\Phi`$ without inserting $`\nu`$ in its evolution. The cell is fixed by three conditions.

* At $`t=0`$ all Fourier coefficients are real, and for the untwisted reference they are even in $`j`$. Normalize to density 1. Prescribe the first cosine amplitude of the density, $`D=2(|b|^2)_1`$, at this section.
* At $`T/4`$ impose $`\operatorname{Im}[i^j b_j/b_0]=0`$. Together with real initial coefficients and the drive symmetry these reflection conditions imply $`b_j(T/2)=(-1)^j e^{-i\nu T/2}b_j(0)`$, with $`\nu=-4\arg b_0(T/4)/T`$ modulo the corresponding branch choice. In fact the Fourier equations have real coefficients after extracting $`i\partial_t`$ and are invariant under the half-cell shift. Reflecting about $`T/4`$ complex-conjugates the amplitudes up to that shift and the common phase. The same argument works at nonzero $`w`$ with **independent** positive and negative Fourier coefficients.
* Solve for $`K`$ as well as the amplitudes at prescribed $`D`$. This avoids assuming one can fix $`K`$, contrast and density independently on a locked orbit. For the derivative solve release $`D`$, fix $`K`$ or its small changes, and solve the quarter-period equations at perturbed $`n,K,w`$. Compute $`\mathcal E_K`$ by integrating over a quarter cycle (the squared amplitudes repeat by reflection), and $`\mathcal E_w`$ from the conserved cell momentum.

For an independent test define $`h_j=[(jK+q)^2+q_y^2]/2`$ and Fourier multiplication matrices $`F=g|b|^2`$, $`G=g b^2`$. The Bloch vector is the pair of coefficients of $`\delta b,\delta b^*`$ at the **same** Bloch shift. Its propagator follows


```math
i\partial_t\binom{a}{d}=
 \begin{pmatrix}
 h+2F&G\\ -G^*&-h-2F^*
 \end{pmatrix}\binom{a}{d}.
```


Here the stars on matrices are entrywise conjugation for the spatially even background. The laboratory-frame field is not periodic. Fold the propagator at $`T/2`$ by multiplying each row by $`(-1)^j`$ and the particle and hole rows by opposite phases $`e^{\pm i\nu T/2}`$. This changes the sign of odd carrier harmonics without translating the slow envelope. Eigenvalues $`\lambda`$ of the folded step give frequencies $`2i\log(\lambda)/T`$ near zero. Squaring the step evolves the full subharmonic period in the rotating frame.

## Numerical result for the long-wave limit

For a reference scale, choose $`M=1.66^2/H`$ so that the *unpatterned* sound speed would be 1.66. This calibrates one scale to the observed transverse slope. The transverse speed of the patterned system is still a prediction. I also use the reported nominal $`M=2\pi\times.300`$ per ms as a control. Use the three reported drive and contrast pairs. Contrast here is the first harmonic of the density divided by its mean, as for a sinusoidal fit. Do not impose an additional constraint that the selected $`K`$ be exactly the imprint value $`\pi/4`$ per micrometre.

The table uses the reference scale, $`J=7`$. The wave number is now in inverse micrometres, the next four coefficients are dimensionless, and the last two columns are the squared sound speeds in physical units. Multiply scaled $`s`$ by $`HM`$.

|$`\sigma`$|$`r`$|$`D`$|wave number|$`A`$|$`C`$|$`B`$|$`\chi`$|low $`c^2`$|high $`c^2`$|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| + |.22|.23|.768|1.123|.329|.823|−.256|−7.85|3.88|
| + |.30|.25|.766|1.116|.321|.805|−.250|−7.86|3.84|
| + |.40|.31|.777|1.124|.362|.902|−.332|−6.52|4.12|
| − |.22|.23|.822|1.203|.558|1.493|.426|1.01|15.04|
| − |.30|.25|.836|1.219|.614|1.673|.342|1.28|18.94|
| − |.40|.31|.856|1.241|.703|1.926|.428|1.03|18.65|

* With high interaction at the crest, the sign of the relative-twist susceptibility precludes the interpretation as a positive normal fraction. There is an exponentially growing long-wave branch. At the middle contrast the other branch, of speed 1.96, by itself could look persuasive.
* With low interaction at the crest, the two slopes are real. At the middle contrast they are about 1.13 and 4.35 and the phase stiffness is .658. Neither the stiffness nor the splitting agrees quantitatively. Moreover the full matrix has a growing mode already at zero Bloch wave number, of rate .084 per ms in this case. The underlying exact solution can be followed indefinitely without perturbations, but its use to describe a prepared stripe is restricted to the time before ambient perturbations grow large. The amplitude e-folding times for this family range from about 9 to 14 ms. A small seed can allow several periods of linear response.
* The microscopic $`B`$ increases on the second branch. Even $`B/\chi`$ is nonmonotone. Thus the observed softening has no direct explanation as a reduction of the adiabatic elastic derivative on that branch.

## What a finite-duration measurement can see

To distinguish this failure at long wavelength from the question of observable oscillations, keep the **same** linearized microscopic evolution and use two imprint channels. At the initial strobe a unit condensate-phase change and a unit stripe-phase change give the respective tangent columns $`i(b,-b)`$ and $`i(j b_j,j b_j)`$ with Bloch wave number $`q`$. For the latter, the sign convention is a shift of the argument $`X\to X+\delta\theta_l`$. After each folded step form the density variation by convolution of the initial real even $`b`$ with $`a+d`$. In the first channel read the zeroth carrier harmonic. In the second read the difference of the $`+1,-1`$ harmonics divided by $`iD`$. The latter is 1 at launch, i.e. a displacement in stripe-phase units. Repeat the first channel with transverse instead of longitudinal wave vector. This defines an ideal bulk experiment.

Take physical wave numbers $`.15,.20,.25,.30,.35`$ per micrometre, spanning the range in Fig. 4. Use strobes separated by $`1/.44`$ ms. Following the sinusoidal forms of Methods, Eqs. (10) and (12), fit $`a_0+a_1 e^{-\Gamma t}\sin(\omega t)`$ to the phase response and replace sine by cosine for the displacement. Here the offset is free and $`a_1\ge0`$. Use uniform weights, search $`.045\le\omega\le1.38`$ radians/ms and $`0\le\Gamma\le.3`$ per ms by a grid followed by nonlinear least squares. The upper frequency is just below Nyquist. Fit frequencies against wave number through the origin in each channel. Denote the fitted slopes by $`v_s,v_l,v_y`$ in the order longitudinal phase, displacement and transverse phase. To emulate the extraction that drops the mixed derivative, report


```math
\beta_{\rm app}=v_s^2+v_l^2-v_y^2,\qquad
 f_{\rm app}=\frac{v_s^2v_l^2}{v_y^2\beta_{\rm app}}.
```


These are **apparent** parameters. The first one estimates $`B/\rho_n`$ only under the assumptions of the two-sound inversion. The finite wave numbers need not be hydrodynamic, and there can be many poles as well as instability. A decaying-sinusoid fit over a short interval is a diagnostic here. Weights, spatial projections and preparation differ from a reduction of raw experimental images.

For the low-interaction crest branch, at the reference scale with seven samples including launch (through 13.64 ms), I find

|$`D`$|$`v_s`$|$`v_l`$|$`v_y`$|$`\beta_{\rm app}`$|$`f_{\rm app}`$|
|---:|---:|---:|---:|---:|---:|
|.23|1.604|1.987|1.690|3.665|.971|
|.25|1.583|1.930|1.693|3.366|.968|
|.31|1.517|1.730|1.702|2.396|.992|

The finite-time slopes are on the observed scale. In the middle row the lattice slope agrees well, the phase speed is high by .08, and the apparent fraction exceeds .94 by about .03. The drop in $`\beta_{\rm app}`$ comes chiefly from the **displacement response**, with a much smaller change of transverse sound. This is a dynamical effect of the driven cell. Even for the same periodic solution the apparent parameters do not equal the derivatives above. At nominal $`M`$, wave numbers for this branch are .791, .805, .826, and the corresponding seven-sample apparent moduli are 3.82, 3.50, 2.57. With high interaction at the crest and the reference scale, the modulus trend is instead 4.15, 4.37, 5.18.

There are strong warnings against interpreting the agreement of some slopes as proof of static hydrodynamics. On the low-interaction crest branch at the reference scale, maximum relative displacement-fit residuals over the five wave numbers (RMS residual over signal standard deviation) are .17, .31, .48 in the seven-strobe fits. Extending to ten samples gives apparent moduli 2.92, 2.40, 1.73 and fractions .982, 1.003, 1.070. Already at intermediate contrast a single damped sinusoid misses important structure. This suggests an experimental discrimination: check sensitivity to fit duration and to the relative phase between density crest and interaction, instead of inferring an elastic coefficient from one pair of slopes.

## Checks and limits of the answer

[check.py](check.py) computes both methods and [output.txt](output.txt) reports all cases. The independent mixed derivatives $`K\partial_n\mathcal E_K`$ and $`K\partial_K\nu`$ agree within $`10^{-5}`$. Shooting closure errors at half the subharmonic period are below $`10^{-8}`$ in field amplitude. At scaled $`q=.00045`$, the four near-zero Bloch eigenfrequencies give squared slopes within .009 in physical units of the derivative calculation. This local slope test probes the periodic bulk problem and does not require the experimental cloud to support such a small momentum.

In the reference cases increasing the harmonic cutoff from 5 to 7 while halving the derivative step from $`.00002`$ to $`.00001`$ and tightening integration tolerances changes the tabulated squared speeds by less than .024 and either set of finite-fit parameters by less than .001. The checks test numerical accuracy, not uniqueness or exhaustiveness of locked branches. In particular, a long-lived pattern need not be an exact periodic orbit of the infinite driven GPE. Its amplitude, residual collective motion, size, damping and preparation phase can matter.

Thus these microscopic equations can generate the observed *trend* and two distinct finite-time propagation scales. For the two natural standing locks tested, they do not yield a simultaneous quantitative description by a pair of stable long-wave sounds, a nearly constant 94% stiffness and a softening relaxed layer modulus. A quantitative inference for the actual trapped cloud would need the prepared time-dependent state and probe protocol. The quoted contrast and drive alone do not fix a superfluid fraction.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
