# Readout and time-window sensitivity of the 300 Hz stripe response

Seven samples end at 13.6 ms while Fig. 4b extends to about 23 ms. The review rerun with eleven samples gives 4.87, 6.00, 5.04 and with twelve gives 5.13, 5.75, 3.85. No one of these short fits establishes the trend.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9863#issuecomment-8118811714) discusses the limitation and motivates this revision.

The fitted trend depends on the readout and the length of the observation window.

### Nominal comparison first

I use chemical potential divided by $`\hbar`$ of $`2\pi\times300`$ Hz, the reported imaging phase, peak-to-trough contrast calibration and tracking of maxima and minima with equal weights. I calculate the extrema of the ideal density, an approximation to the experimental local Gaussian fits. With cutoff $`J=7`$ and seven samples the speed units are micrometres per millisecond and $`\beta_{\rm app}`$ is in squared speed units. Fits refer to finite wave numbers and durations. The definitions and preparation choices follow below.

| contrast | phase slope | lattice slope | transverse slope | $`\beta_{\rm app}`$ | $`f_{\rm app}`$ | largest relative displacement residual |
|---:|---:|---:|---:|---:|---:|---:|
|.23|1.693|2.252|1.781|4.765|.962|.094|
|.25|1.669|2.337|1.784|5.065|.944|.196|
|.31|1.606|2.485|1.794|5.541|.894|.490|

The near-.94 fit at .25 coincides with a lattice slope of 2.34 versus the measured 1.94. The true small-wave-number squared speeds there are 1.463 and 18.562, the pinned fraction is $`1-.32046\simeq.680`$, and the zero-wave-number growth is .087 per ms. These diagnostics disagree with a stable two-sound interpretation. The often closer harmonic slopes below are sensitivity controls, including a separate recalibration to about $`2\pi\times269`$ Hz by matching the transverse reference speed. They do not reproduce the experimental extraction protocol.

## Measured target and preparation

[Liebster et al., Eq. (2), Fig. 4 and Methods](https://arxiv.org/abs/2503.10519) report speeds in micrometres per millisecond of about 1.94, 1.50 longitudinally and 1.66 transversely, with inferred $`f_s\simeq.94`$, $`B/\rho_n\simeq3.3`$ in squared speed units. Increasing drive depth and contrast gives a decrease of the last quantity, with little change in the inferred fraction. I examine the contact GPE in the locally flat interior, without an added relaxation model. A constant part of $`V`$ is absorbed in the phase. This is also an exact translation-invariant setup for the bulk question. It excludes edges, heating, other transverse patterns and the eventual conversion of stripes into a square lattice. The bulk reduction assumes length scales short compared with changes of the background and long compared with the cell for the asymptotic calculation. I also compute the response at finite wave numbers without the latter assumption.

Use units of time $`1/M`$, length $`\sqrt{H/M}`$ and density $`n_0`$, with $`H=\hbar/m=1.628`$ square micrometres per millisecond for potassium-39 (rounded), $`M=g_0 n_0/\hbar`$ in radians per millisecond. The drive frequency is 440 Hz. Set the subharmonic period $`T=M/.22`$ in scaled units. Choose time origin at a reflection point, so $`g=1+\sigma r\cos(4\pi t/T)`$ where $`\sigma=\pm1`$ specifies whether the first contrast crest occurs at high or low interaction. These are **different** locked states for the same sine drive. A translation by half a stripe period reverses the first harmonic but does not interchange these locks.

[Pages 2, 6 and 9 of the preprint](https://arxiv.org/pdf/2503.10519) specify three distinct details of the comparison.

* For a sine drive $`1-r\sin(\omega_d t)`$ the imaging phase is a quarter drive period past an integer period. Thus $`\sigma=-1`$ places our reference section at the experimental interaction minimum. I use $`\sigma=+1`$ as a phase control. The imaging phase specifies the time at which to measure the spatial contrast. It does not determine the whole orbit.
* The contrast accompanying Fig. 4 is $`D_{\rm pk}=(I_{\max}-I_{\min})/(I_{\max}+I_{\min})`$ in the central, transversely integrated one-dimensional density $`I`$. At $`r=.22,.30,.40`$ the targets are $`.23,.25,.31`$. For an ideal uniform transverse profile the integration multiplies both extrema by the same constant, which cancels.
* Fig. S2 also describes extracting contrast with a sine fit. On a periodic cell, least squares at the carrier with uniform weight over an integral number of periods gives the first harmonic divided by the mean, here $`D`$. It equals $`D_{\rm pk}`$ for a sinusoid but generally differs for the computed cells. I retain the original harmonic calibration as a comparison and redo the calculation with the Fig. 4 ratio below. Neither assumes access to raw image data.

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

## Long-wave limit with the first-harmonic calibration

For a reference scale, choose $`M=1.66^2/H`$ so that the *unpatterned* sound speed would be 1.66. This calibrates one scale to the observed transverse slope. The transverse speed of the patterned system is still a prediction. I also use the reported nominal $`M=2\pi\times.300`$ per ms as a control. First use the three reported contrast numbers as harmonic amplitudes $`D`$. This reproduces the original sinusoidal-fit convention for comparison. Do not impose an additional constraint that the selected $`K`$ be exactly the imprint value $`\pi/4`$ per micrometre.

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

## Finite-duration fits with the first-harmonic calibration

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

There are strong warnings against interpreting the agreement of some slopes as proof of static hydrodynamics. On the low-interaction crest branch at the reference scale, maximum relative displacement-fit residuals over the five wave numbers (RMS residual over signal standard deviation) are .17, .31, .48 in the seven-strobe fits. Extending to ten samples gives apparent moduli 2.92, 2.40, 1.73 and fractions .982, 1.003, 1.070. Already at intermediate contrast a single damped sinusoid misses important structure. A useful experimental test would be to vary the fit duration and the relative phase between the density crest and interaction.

## Direct comparison with the spatial contrast in Fig. 4

At the strobe let $`c_h=\sum_j b_{j+h} b_j^*`$ with zero extension outside the cutoff. Symmetry makes the coefficients real. Use the full density polynomial



```math
I(X)=c_0+2\sum_{h=1}^{2J}c_h T_h(\cos X),\qquad c_0=1 ,
```



where $`T_h`$ are Chebyshev polynomials. Evaluate both endpoints and all real roots of the derivative with respect to $`\cos X`$ in $`(-1,1)`$. As a separate check on the original and recalibrated cells, require both extrema to agree within $`10^{-6}`$ with the results on 8,193 equispaced points in $`X`$ over $`[0,\pi]`$.

For each original $`D`$ solution at each drive depth, move from its actual $`D_{\rm pk}`$ to the experimental target in three equal steps of $`D_{\rm pk}`$. Carry forward **all** the amplitudes and $`K`$ as the initial guess. Require the largest change in any independent amplitude or scaled $`K`$ to be below .015 per step and shooting residuals below $`10^{-8}`$. This specifies a numerical selection rule. Simply inverting the map from $`D`$ to $`D_{\rm pk}`$ across separate shooting solutions can select a different branch. Release the calibration in computing the derivatives, as before.

For the reference scale at the experimental phase with $`J=7`$ the first contrast column below shows the **actual** peak-to-trough contrast of the previous harmonic calibration. The next two columns give the target now imposed and the resulting harmonic amplitude. The remaining columns apply to the recalibrated cells.

|$`r`$|previous $`D_{\rm pk}`$|target $`D_{\rm pk}`$|new $`D`$|wave number|$`B`$|$`\chi`$|low $`c^2`$|high $`c^2`$|zero-$`q`$ growth per ms|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|.22|.23759|.23|.22307|.82133|1.492|.388|1.119|15.85|.067|
|.30|.25883|.25|.24200|.83503|1.672|.312|1.382|20.11|.081|
|.40|.32565|.31|.29905|.85532|1.694|.418|.983|17.41|.109|

The strobe has the largest spatial contrast among 65 evenly spaced time samples over $`[0,T/4]`$ in these calculations. Reflection and translation repeat this contrast trace over the remaining cycle. This is a timing check on a grid. At $`r=.30`$ the computed pinned stiffness is about .688, and the two speeds are about 1.18 and 4.48. The calibrated stripe is unstable even at $`q=0`$. At high contrast, the inferred increase in $`B`$ from the middle point has become quite small. The endpoint change is still positive, and the relaxed derivative gives no explanation of a decreasing experimental modulus.

For the same seven-sample fit with harmonic displacement readout, the new results are

|$`D_{\rm pk}`$|$`v_s`$|$`v_l`$|$`v_y`$|$`\beta_{\rm app}`$|$`f_{\rm app}`$|worst relative displacement residual|
|---:|---:|---:|---:|---:|---:|---:|
|.23|1.609|1.989|1.689|3.693|.972|.170|
|.25|1.589|1.936|1.692|3.412|.969|.312|
|.31|1.528|1.736|1.700|2.455|.991|.490|

The shifts in $`\beta_{\rm app}`$ due to recalibration are below .06 for all three points on this branch. The decreasing trend survives on this rescaled harmonic control only in the sense of that estimator. Ten samples instead give 2.950, 2.419, 1.721 with $`f_{\rm app}=.982,1.002,1.072`$. The opposite timing control at $`J=7`$ has negative $`\chi`$ throughout, and gives seven-sample values 4.11, 4.27, 4.78. In this control the change of contrast convention is quantitatively important. For example, the old $`.31`$ harmonic solution actually has $`D_{\rm pk}=.387`$ to three decimals.

### What if displacement is read from the locations of the extrema?

The experimental collective-mode analysis on p. 10 uses Gaussian fits around maxima and minima. As a sensitivity test, keep $`D_{\rm pk}`$ for calibration and use shifts of the actual extrema in the ideal periodic density. If the perturbation is the real part of $`e^{iqx} U(X)`$, stationarity of the displaced extremum at $`X=\xi`$ gives the complex argument-shift amplitude



```math
-K\delta x\, e^{-iqx}=\frac{(\partial_X+iq/K)U(\xi)}{I''(\xi)} .
```



Here $`\delta x`$ is the complex linear shift before taking its real part. This follows by expanding the total spatial derivative of the perturbed density, whose unperturbed second derivative is $`K^2 I''(\xi)`$. I average the real parts of these demodulated amplitudes at $`\xi=0,\pi`$ with equal weights. The program checks their opposite curvatures, their contrast against the full extremum search and a unit signal at launch. This is a test of what features of the density are tracked. It omits the optical transfer function, Gaussian fitting windows, finite cloud, experimental weights and the detailed preparation sequence.

At the reference scale and the experimental phase with $`J=7`$, only $`v_l`$ and the quantities derived from it change in the seven-sample comparison.

|$`D_{\rm pk}`$|$`v_l`$ from locations|$`\beta_{\rm app}`$|$`f_{\rm app}`$|worst relative displacement residual|
|---:|---:|---:|---:|---:|
|.23|2.203|4.588|.960|.154|
|.25|2.251|4.729|.945|.217|
|.31|2.023|3.533|.935|.482|

The high-contrast value remains below the low-contrast value, but now the middle point exceeds the first. Even at the middle contrast, an apparent fraction close to .94 comes with a displacement slope well above 1.94. Extending this fit to ten samples gives 4.89, 5.38, 2.01. For the last point the displacement residual reaches .631 and $`f_{\rm app}=1.030`$. A single-frequency interpretation is unreliable there.

At nominal $`M=2\pi\times.300`$ the seven-sample $`\beta_{\rm app}`$ at $`J=7`$ decreases from 3.86 through 3.56 to 2.67 using harmonic displacement, yet **increases** from 4.76 through 5.06 to 5.54 using extremum displacement. At $`J=5`$ the latter values are 4.76, 5.06, 5.53. The worst relative displacement residual reaches .49 for the last fit. Both readouts use the *same* peak-to-trough contrast and the *same* linear evolution. A change in what is tracked can therefore reverse the apparent trend in this model. Inferring a pole from these short fits would be unsafe.

### Two branches for the same drive, imaging phase and contrast

For $`r=.40`$, $`D_{\rm pk}=.31`$, $`\sigma=-1`$ and the reference scale, start the same procedure instead at harmonic $`D=.2805`$. Both resulting cells pass the spatial contrast test. Here is the finer $`J=9`$ comparison. The sign of the real $`b_4`$ refers to $`b_0,b_1>0`$ at the strobe.

|starting $`D`$|final $`D`$|$`b_4`$|wave number|$`B`$|$`\chi`$|low $`c^2`$|high $`c^2`$|seven-sample harmonic $`\beta_{\rm app}`$|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|.31|.299055|.003486|.855318|1.694|.418|.983|17.41|2.455|
|.2805|.280459|−.007290|.853662|8.02|−.115|−185.5|3.48|2.548|

The change of sign of $`\chi`$ and the unstable long-wave root are substantial even though the short-window parameters are close. Neither solution is a stable two-sound explanation. The second solution is a sensitivity test and makes no claim of accessibility from the experimental initial conditions. At $`J=7`$ and the same fine tolerances it gives $`B=8.08`$, $`\chi=-.1154`$ and squared speeds $`-185.7,3.49`$. The low-$`q`$ comparison on that solution needs particular care. An exploratory $`J=5`$ test at scaled $`q=.00008`$ missed the derivative result by about 1.1 in squared speed. With $`J=7,9`$, difference step $`2\times10^{-7}`$, relative integration tolerance $`3\times10^{-12}`$ and $`q=.00001`$, the direct and derivative squared speeds for each cutoff agree within .002. The change *between* cutoffs is larger than that agreement. Numerical precision within a truncated model and convergence with cutoff are separate tests.

## Checks and limits of the answer

[The baseline code](baseline.py) and [its output](baseline-output.txt) give both methods and the complete original set of cells. [check.py](check.py) repeats the nominal calculations and adds [readout tests](output.txt). The independent mixed derivatives $`K\partial_n\mathcal E_K`$ and $`K\partial_K\nu`$ agree within $`10^{-5}`$. Shooting closure errors at half the subharmonic period are below $`10^{-8}`$ in field amplitude. For the original harmonic calibration at scaled $`q=.00045`$, the four near-zero Bloch eigenfrequencies give squared slopes within .009 in physical units of the derivative calculation. This local slope test probes the periodic bulk problem and does not require the experimental cloud to support such a small momentum.

For the original harmonic calibration at the reference scale, increasing the harmonic cutoff from 5 to 7 while halving the derivative step from $`.00002`$ to $`.00001`$ and tightening integration tolerances changes the tabulated squared speeds by less than .024 and either set of finite-fit parameters by less than .001.

For the $`D_{\rm pk}`$ continuation at the reference scale the $`J=5,7`$ runs use respective difference steps $`.000004,.000001`$, relative integration tolerances $`10^{-10},3\times10^{-11}`$ and scaled test wave numbers $`.00015,.00008`$. The within-cutoff Bloch comparison agrees within .009 in squared speed. The maximum change on increasing the cutoff is below .097 for the squared speeds and below .020 over both sets of fit parameters and both windows. The largest differences occur at $`r=.40,\sigma=-1`$. There the finer $`J=9`$ check on the main continuation gives squared speeds .9832 and 17.408 and a seven-sample location-based $`\beta_{\rm app}=3.535`$, compared with .9835, 17.411 and 3.533 at $`J=7`$.

The checks test numerical accuracy. They do not establish uniqueness or exhaustiveness of locked branches. In particular, a long-lived pattern need not be an exact periodic orbit of the infinite driven GPE. Its amplitude, residual collective motion, size, damping and preparation phase can matter.

### Sensitivity of the nominal fits

I repeated the peak and trough analysis at the nominal chemical potential with each one of the five wave numbers omitted in turn, refitting the slopes. At the three contrasts the ranges of $`\beta_{\rm app}`$ are 4.645–4.810, 4.877–5.140 and 5.315–5.665. The increasing order survives every such omission. This is a deterministic sensitivity check, not a confidence interval.

To isolate *how* extremum tracking affects the comparison I also applied a Gaussian point-spread function of standard deviation $`\sigma_x`$ to the density **after preparing the same state**, before finding the linearized displacements. Write $`\zeta=K\sigma_x`$. The density curvature contribution at harmonic $`h`$ acquires $`e^{-\zeta^2 h^2/2}`$, whereas the perturbation derivative acquires $`e^{-\zeta^2(h+q/K)^2/2}`$. This follows from their different physical momenta. I retain the nominal phase and transverse probes. The contrast labels here describe the unsmoothed preparation. No optical width has been inferred from the experiment. For $`\zeta=0`$ I separately tested using just the peak or just the trough.

| displacement readout | $`\beta_{\rm app}`$ at .23 | at .25 | at .31 |
|---|---:|---:|---:|
|peaks only|5.391|5.844|7.081|
|troughs only|4.011|3.813|2.987|
|equal, $`\zeta=.25`$|4.711|4.940|5.110|
|equal, $`\zeta=.50`$|4.551|4.636|4.387|
|equal, $`\zeta=.75`$|4.291|4.216|3.649|
|equal, $`\zeta=1`$|3.936|3.663|2.771|

The response is sensitive to which extrema enter the fit and which Fourier components reach the image. A slope reversal obtained by changing this observable supplies no evidence for the measured softening without a measured imaging response and a consistent contrast calibration. The large high-contrast residual also limits what a single damped frequency can mean here.

**Conclusion.** The cell theory and the Bloch calculations give a longitudinal response, but these specific branches do not simultaneously account for the two velocities, the inferred superfluid fraction and the observed softening. The seven-sample extremum fit gives a high lattice speed. Its apparent modulus trend is window-dependent. I have not exhausted the driven GPE solutions. Cloud preparation, imaging, finite extent and departure from exact periodicity remain possible sources of the discrepancy.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
