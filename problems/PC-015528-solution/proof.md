# Two sign changes of the outgoing Hall angle driven by pump back-action

I use a crystal designed for one skyrmion, a tilted idler, no incoming signal, and a broad normally incident pump. Keep pump and sample fixed and increase *incident idler* power. The output propagation direction first loses its transverse component, reverses, then reverses again. The lateral displacement stays on the original side in the sampled runs. Here the Hall signal means the component antisymmetric under reversal of the grating winding. It includes nonadiabatic transport. A measurement of this signal alone does not determine the instantaneous skyrmion number.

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
* This is empirical convergence for a specified propagation problem. The sweep suggests zero crossings between 3 and 4 and between 7 and 9. It does not locate them precisely or exclude further crossings. The direction change need not be quantized, adiabatic or universal. This broad plane pump model neglects finite apertures, pump edges, other nonlinearities, damage and carrier-scale poling corrections. Feasible absolute powers depend on the material and operating format.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
