# Diffracting three-wave feedback and parameter-dependent Hall reversals in a skyrmion grating

Corrected row 13 at flux ratios 2 and 5 using scan.txt, set 13, refinement 0. The respective values of 10³ Vᵧ are −58.65 and −48.89. The signs are unchanged.

I use a crystal designed for one skyrmion, a tilted idler, no incoming signal, and a broad normally incident pump. Keep pump and sample fixed and increase *incident idler* power. For the reference parameters the **transverse** slope changes sign twice. Both reversals depend on the incident beam, grating and diffraction constants. Many settings give only negative sampled slopes. The lateral displacement stays on the original side in the sampled runs. Here the Hall signal means the component antisymmetric under reversal of the grating winding. It includes nonadiabatic transport. A measurement of this signal alone does not determine the instantaneous skyrmion number.

## Crystal and scaling

Use the phase-matched Fourier component of the quadratic susceptibility, lossless positive-frequency carriers at $`\omega_s=\omega_i+\omega_p`$, paraxial propagation, no spatial walkoff and CW or temporally flat illumination with negligible group delay over the sample. Work in flux amplitudes. Scale transverse distance by $`R`$, axial distance by $`Z_0=R/\theta`$, with $`\theta`$ the small input tilt in $`+x`$. Take $`k_i R\theta=Q=20`$, $`k_i/k_s=0.8`$, $`k_i/k_p=4`$ (e.g. frequency ratios $`4:5:1`$ at equal phase indices). Use $`z=0`$ at mid-crystal.

Let $`\beta(r)=\pi(1-r)^2(1+2r)`$ for $`r<1`$ and zero outside. Set



```math
a=3\sin\beta\, e^{is\varphi},\qquad h=3\cos\beta,\qquad
g=a\,e^{2izh},\qquad s=\pm1 .
```



This specifies the modulus, azimuthal phase and local longitudinal slope of the effective grating, including its phase origin. For instance a real periodically poled structure can use the first harmonic with local strength set by duty cycle and phase by translation. The residual mismatch slope in wave-number units is $`2h/Z_0`$, added to the uniform carrier compensation in this phase convention. This is a specification at the envelope level, not a simulation of individual domains. Choose the reference pump photon flux density $`J_p`$ to make the **maximum** undepleted coupling $`3/Z_0`$. If calibrated by the flat-grating small-conversion efficiency per pump flux per length squared $`C`$, then $`J_p=9/(C Z_0^2)`$. Example dimensions with $`R=100`$ micrometres and $`\theta=0.01`$ are $`k_i=20`$ inverse micrometres, $`Z_0=10`$ mm, coupling $`300`$ inverse metres and sample length $`32`$ mm.

Measure the pump $`P`$ in units $`\sqrt{J_p}`$ and idler $`I`$ and signal $`S`$ in units $`\sqrt{\rho J_p}`$, with $`\rho`$ the incident peak idler to pump photon flux density ratio. At $`z=-1.6`$ launch



```math
P=1,\qquad S=0,\qquad
I=\exp\left[-\frac{(x+1.6)^2+y^2}{2w^2}+iQx\right],\quad w=0.4.
```



The idler input power on the plane is $`\rho\, J_p\hbar\omega_i\,\pi w^2R^2`$. In units of pump power through a disk of radius $`R`$ this is $`0.64\rho`$ for the indicated frequency ratios. $`\rho=0`$ means the small-probe limit.

## Dynamics and source of the deformation

With $`D_j=k_i/(2Qk_j)`$, the laboratory envelope equations are



```math
\begin{aligned}
 iI_z&=-D_i\nabla^2 I-g^*P^* S,\\
 iS_z&=-D_s\nabla^2 S-g P I,\\
 iP_z&=-D_p\nabla^2 P-\rho g^* I^*S.
\end{aligned}
```



In common units the local Hamiltonian interaction density is $`-(g S^*P I+\mathrm{c.c.})`$ with all three waves in pump units. The distinct conjugations and factor $`\rho`$ are important. With photon currents $`\mathbf j_j=2D_j\operatorname{Im}(j^*\nabla j)`$ for envelopes $`j`$, the density-source terms (after adding current divergences) are $`+2\operatorname{Im}(gPIS^*)`$ for the idler, its negative for the signal, and $`\rho`$ times the idler source for the pump. Thus the two integrated constants are $`\int(|I|^2+|S|^2)`$ and $`\int(|P|^2-1+\rho|S|^2)`$. Their frequency-weighted combination also conserves optical power.

To extract the texture define $`\psi=\operatorname{diag}(e^{izh},e^{-izh})(I,S)^T`$. Then the Hamiltonian for $`\psi`$ has kinetic terms $`D_j(-i\nabla-\sigma_z z\nabla h)^2`$ on the two rows and potential $`-\mathbf M\cdot\boldsymbol\sigma`$ with



```math
M_+=M_x+iM_y=aP,\quad M_z=h,\qquad
 \partial_z M_+=iD_pa\nabla^2P+i\rho|a|^2\psi_i^*\psi_s .
```



This extends [Karnieli et al., Eqs. (1)–(2) and Discussion](https://www.nature.com/articles/s41467-021-21250-z). The local drive is a transverse spin **coherence** transported by the flowing light, not a torque proportional just to scalar intensity. It can change both magnitude and direction and pump diffraction transports that response. In particular, the first correction to $`P`$ is $`i\rho\int_{-1.6}^z e^{iD_p(z-z')\nabla^2} g^*(z') I_0^*(z') S_0(z')\,dz'`$ with subscript zero denoting the undepleted solution. In the laboratory frame there is no need to neglect or approximate the vector potential. A plane-wave geometric phase as in [fully nonlinear conversion](https://arxiv.org/abs/2003.03075) does not determine this spatial current.

For an instantaneous nonsingular texture, its degree in the convention $`\int\hat{\mathbf M}\cdot(\partial_x\hat{\mathbf M}\times\partial_y\hat{\mathbf M})/(4\pi)`$ is



```math
\mathcal S(z)=-s-\operatorname{wind}_{r=1/2}P(z).
```



Indeed $`h`$ is negative inside that circle and positive outside. Each disk (compactify the outside at infinity) maps into a contractible closed hemisphere with shared boundary on the equator. Contract to the radial extensions of the equatorial map, which runs from south at the center to north at infinity. Its degree is minus the equatorial winding. Hence a pump zero matters for this index only when it crosses the equator.

## Output

At the exit $`z=1.6`$ use flux observables with $`F=\int(|I|^2+|S|^2)`$. The signal fraction is $`C_s=\int|S|^2/F`$. Define



```math
Y=\int y(|I|^2+|S|^2)/F,\qquad
 \mathbf V=\int(\mathbf j_I+\mathbf j_S)/F.
```



Thus $`RY`$ is the transverse offset and $`\theta V_y`$ the paraxial slope of the combined photon centroid when propagated freely with the same diffraction coefficients beyond the nonlinear region. The change of azimuth is $`\arctan(V_y/V_x)`$. Reflection in $`y`$ sends $`s`$ to $`-s`$ and changes the signs of $`Y,V_y`$ exactly in the plane model. In particular no winding-even subtraction is needed for the specified centered launch.

Use the peak over propagation of $`\|a(P-1)\|_2/\|a\|_2`$ for texture deformation $`d`$, and similarly $`\|a\operatorname{Im} P\|_2/\|a\|_2`$ for quadrature $`d_\perp`$ (both referred to the incident transverse texture). For $`s=1`$ the base numerical sweep gives

| $`\rho`$ | $`V_x`$ | $`V_y`$ | $`Y`$ | $`C_s`$ | $`d`$ | $`d_\perp`$ |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | .899 | −.02666 | −.05146 | .604 | 0 | 0 |
| .5 | .896 | −.02461 | −.04862 | .599 | .074 | .051 |
| 2 | .883 | −.01367 | −.03680 | .541 | .330 | .190 |
| 3 | .859 | −.00186 | −.02665 | .442 | .516 | .309 |
| 4 | .843 | +.00537 | −.02106 | .354 | .677 | .399 |
| 5 | .839 | +.00576 | −.02102 | .296 | .793 | .435 |
| 7 | .847 | +.00140 | −.02447 | .226 | .921 | .463 |
| 9 | .859 | −.00201 | −.02687 | .186 | .957 | .502 |

In the fine runs at $`\rho=0,5,9`$, with the example tilt, the three output slopes are about $`-267,+57,-21`$ microradians. Keeping $`P`$ fixed would give the first row at **every** power by linearity. In the nonlinear runs even the local pump intensity falls by up to 36% at $`\rho=.5`$ and by over 99% at $`\rho=2`$. A single peak depletion fraction soon saturates and loses predictive power. Both the phase change and the partition of the flux matter. For example at $`\rho=3`$ the idler alone contributes $`+.00497`$ to $`V_y`$, still outweighed by the signal's $`-.00683`$. At 5 the positive idler contribution is about $`+.00714`$ and the signal's contribution just about $`-.00139`$.

At $`\rho=5`$, the pump winding on the equator sampled every 0.4 axial units after launch is $`0,0,0,0,0,-1,0,0`$ on both grids. At $`z=0.8`$ the texture has numerical degree zero and by exit it has regained its original degree. The predicted reversal thus occurs even between exit textures with equal degree. The equatorial minimum modulus at the eight sampled sections is above .07 in both runs. The plateaus between sections and exact space-time positions of zeros are not resolved by this test.

## Numerical checks and scope

[check.py](check.py) uses Fourier diffraction and a Strang split with fourth-order Runge–Kutta for the explicitly $`z`$-dependent local coupling. Combine adjacent free half steps. For internal pump diagnostics use the split fields immediately after the local step, nominally at that step's end and before the final free half step. Accordingly the internal texture diagnostics have an axial sampling or splitting uncertainty of order a step. Sample winding at 256 equally spaced angles with cubic spatial interpolation. The reported `gap` is just a sampled minimum of $`|\mathbf M|/3`$, not a continuous lower bound.

* Base runs have $`192^2`$ points on a periodic square of side 8 and 192 propagation steps. The two Manley–Rowe residuals divided by $`F`$ are below $`3\times10^{-6}`$. At exit less than $`10^{-5}`$ of the combined probe flux lies beyond radius 3.6. For all three fields together the final Fourier power in the outer quarter of either frequency axis, normalized by $`F`$, is below $`6\times10^{-6}`$.
* At $`\rho=0,5,9`$ grid and propagation refinement to $`256^2`$, 384 steps moves $`V_y,Y,C_s`$ by less than $`10^{-4}`$ absolute. At 5, propagation refinement alone reproduces the finer $`V_y`$ within $`10^{-6}`$. Enlarging the periodic width to 12 at fixed base mesh and step gives $`V_y=.00576422`$ versus .00576421. Winding reversal at 5 reproduces the reflection rule to $`10^{-5}`$. See [output](output.txt) for raw comparisons.
* This is empirical convergence for a specified propagation problem. The table above is for the reference parameters. The broader calculation below brackets its two reversals more closely. The direction change need not be quantized, adiabatic or universal. This broad plane pump model neglects finite apertures, pump edges, other nonlinearities, damage and carrier-scale poling corrections. Feasible absolute powers depend on the material and operating format.

## Power scan across beam, grating and diffraction settings

Set $`D=k_i/k_p`$, use equal phase indices so $`k_i/k_s=D/(D+1)`$, and replace **both** 3s in $`a,h`$ by $`M`$. Each row is a separate fixed device and launch geometry. Its coupling calibration uses $`M^2`$ in place of 9 and its input power in pump-disk units is $`\pi^{-1}(\pi w^2)D\rho`$. Thus this is a scan of incident **peak flux ratio**, not equal total idler power across beam waists. Keep the crystal ends at $`\pm 1.6`$ and winding $`s=1`$. $`Q`$ includes the idler wavelength and tilt. The physical angular slope is always $`\theta V_y`$.

Here are $`10^3 V_y`$ at five powers and **all sampled** positive powers in the standard scan $`0,0.5,1,2,\ldots,10,12`$. Other sampled slopes are negative. See [the full scan](scan.txt) for magnitudes, conversion, texture changes and resolved currents at every power. Rows 1–9 vary one parameter at a time. Rows 10–15 change several together.

|ID|$`(w,M,Q,D)`$|0|2|5|9|12|positive samples|
|--:|---|--:|--:|--:|--:|--:|---|
|0|.4,3,20,4|−26.67|−13.67|5.76|−2.06|−8.53|4–7|
|1|.35,3,20,4|−25.51|−14.69|11.27|4.68|−3.21|4–10|
|2|.45,3,20,4|−26.98|−13.40|−3.03|−5.44|−10.30|none|
|3|.5,3,20,4|−26.43|−14.00|−11.73|−6.52|−10.53|none|
|4|.4,2.5,20,4|−35.48|−33.49|−8.65|−3.62|−4.45|none|
|5|.4,3.5,20,4|−20.11|16.89|9.29|−11.33|−20.81|2–6|
|6|.4,3,16,4|−35.54|−46.45|−19.40|−7.31|−11.04|none|
|7|.4,3,24,4|−18.49|7.73|3.22|−4.27|−10.02|2–6|
|8|.4,3,20,2|−4.35|−6.22|−21.96|−19.99|−21.74|1|
|9|.4,3,20,8|−52.34|−58.15|−45.88|−24.20|−22.53|none|
|10|.35,3.5,24,2|−26.66|−10.79|−10.91|−21.54|−19.89|none|
|11|.45,3.5,24,4|−18.25|8.47|−11.54|−12.32|−19.38|1–2|
|12|.35,2.5,16,4|−45.90|−51.42|−41.89|−13.20|−7.23|none|
|13|.45,2.5,16,8|−60.84|−58.65|−48.89|−35.88|−31.20|none|
|14|.375,3.15,21,3.5|−16.21|15.99|10.96|−4.74|−13.01|1–7|
|15|.425,2.85,19,4.5|−36.63|−42.35|−11.77|−6.59|−8.64|none|

In particular the five settings flagged in review all lose the positive interval on this grid. But increasing both $`Q`$ and $`M`$ restores a reversal even at $`w=.45`$ (row 11). The smaller waist at fixed peak ratio in row 1 **extends** the sampled positive range despite lower total power. The spot size relative to the texture matters. The very small positive samples of rows 7, 8 and 14 should be treated as near cancellation. This is a numerical solution at the listed settings, with no interpolation theorem between rows or assertion of a unique positive interval.

### Angular momentum exchanged with the pump

There is an independent check on the back-action. Put $`\ell=-i\partial_\varphi`$ and $`L_j=F^{-1}\int j^*\ell j`$. In the plane, rotation through $`\alpha`$ acting by $`\varphi\mapsto\varphi-\alpha`$ and an extra factor $`e^{is\alpha}`$ on $`S`$ preserves the Hamiltonian even for explicitly $`z`$-dependent $`g`$. Indeed $`g(\varphi-\alpha)=e^{-is\alpha}g(\varphi)`$ and the Laplacians commute with rotation. The generator on the signal is $`\ell-s`$, and the pump has relative flux weight $`1/\rho`$. The incident Gaussian displaced along its momentum has zero mean angular momentum. Consequently


```math
L_I+L_S+L_P/\rho=s C_s.
```


The uniform pump contributes zero including its cross term, by integrating the angular derivative. Equivalently use $`P-1`$ in $`L_P`$ and take the limit zero for $`L_P/\rho`$ at vanishing probe. This argument assumes decaying disturbances and axial symmetry of the crystal apart from its phase winding. At row 0, $`\rho=5`$, the wider level-2 box gives $`.454582+.101428-.260230\simeq .295776`$. The pump carries substantial *negative* angular momentum. At row 9 the level-0 values instead give $`-.085522+.388282+.052435\simeq .345987`$. Angular momentum transfer need not impose a particular sign of the transverse linear momentum.

### Refinement of the expanded scan

[scan.py](scan.py) uses $`(N,B,n)`$ for points per side, box width and steps. The 215 level-0 runs use $`(192,8,256)`$ including seven extra near-zero powers of row 0. The 87 level-1 runs use $`(256,8,512)`$ at $`0,4,5,9,12`$ plus those seven. The 32 level-2 runs use $`(336,12,384)`$ at 5 and 12. The maximum changes relative to level 0 at matching powers are .000176 and .000131 for $`V_y`$ respectively, and below .00020 for both $`Y,C_s`$. The largest balance error over these runs is below $`8.4\times10^{-6}`$. The net angular residual reaches .011 in the periodic square of width 8, which breaks continuous rotations. It falls below .000046 in the level-2 runs. Thus for angular momentum the wider box is important, even when the linear slope is already well resolved.


Finally [wide.py](wide.py) checks 20 further cases on $`(384,12,512)`$, including every family and the marginal positive samples. All signs agree with level 0 at matching powers, with maximum slope difference .000074. At $`\rho=3.1,3.2,7.7,7.8`$ the wider and finer $`10^6 V_y`$ are $`-773,+233,+76,-94`$, respectively. Thus the two **numerical** sign changes in the reference setting are bracketed by $`(3.1,3.2)`$ and $`(7.7,7.8)`$. The wide slopes at the marginal settings $`(7,6),(8,1),(14,1)`$ in (row, power) notation are $`+28,+143,+11`$ in these same units. These comparisons give mesh sensitivity, not rigorous error intervals.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
