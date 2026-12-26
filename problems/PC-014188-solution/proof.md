# Equal-energy temperature can miss even the sign of the transient image force

I use a two-band microscopic oscillator model with a resonant anharmonic exchange process. The force probes a different linear functional of occupations than the energy. Their mismatch can be resolved in the slow-exchange regime of this model. I give the noise requirements separately from the predicted signal.

## Internal groups and optical environment

Consider a neutral dielectric sphere of radius $`R=100`$ nm. Give it two narrow bands of harmonic dipoles with free wavelengths 18 and 9 micrometers, hence $`\omega_h=2\omega_l`$. There are $`M=3\times10^8`$ oscillators per group, one third per Cartesian direction. Write $`u_i=\hbar\omega_i`$, $`d_i`$ for a single oscillator's ground-to-first transition dipole magnitude and $`n_i`$ for mean occupation. Choose

```math
\frac{2M d_i^2}{3u_i}=4\pi\epsilon_0 R^3 s_i,\qquad s_l=s_h=.12 .
```

The left side is the isotropic static polarizability contributed by the band. Assume rapid intragroup equilibration and dephasing, independent dipole fluctuations, and weak coupling to the field. These are specified oscillator parameters, not a fit to a silica sample. The two groups constitute the model heat capacity.

The surface is transparent at the optical trapping wavelength. Approximate the reflected infrared Green tensor by a perfect conducting image times a real amplitude $`\rho=.8`$ in both bands, with vacuum and surroundings at 300 K. This ideal infrared response is an input to the model. Use leading order in dipole coupling, neglecting repeated scattering. The band widths should be small on the scale of the propagation phase change and large compared with collective radiative widths, so that one can use narrow-band kernels and neglect coherent collective emission. For example at the upper band $`M g_h^0/\omega_h`$ below is about $`8\times10^{-5}`$, while a relative width of .002 gives a phase spread below .03 at the largest separation considered.

## Force and cooling rates from the same Green function

Use $`e^{-i\omega t}`$ and $`x=2\omega z/c`$. In units $`(\omega/c)^3/(4\pi\epsilon_0)`$ the reflected electric field per dipole along a horizontal axis is $`\rho e^{ix}(x^{-3}-ix^{-2}-x^{-1})`$, and along the vertical it is $`2\rho e^{ix}(x^{-3}-ix^{-2})`$. These follow from the transverse and longitudinal free-space dipole fields with the horizontal image reversed. Their Cartesian mean divided by $`\rho`$ is

```math
f(x)=e^{ix}(4/x^3-4i/x^2-2/x)/3.
```

The group-averaged free and modified radiative decay rates are

```math
g_i^0=\frac{\omega_i^3 d_i^2}{3\pi\epsilon_0\hbar c^3}
 =\frac{2s_iR^3\omega_i^4}{Mc^3},\qquad
 g_i=g_i^0[1+\tfrac32\rho\,\operatorname{Im}f(x_i)] .
```

Indeed the free-space imaginary Green coefficient in these units is $`2/3`$. Write $`b_i=n_{\rm B}(\omega_i,300\,{\rm K})`$.

Measure the normal force **change from equilibrium**, positive away from the surface. This subtracts any temperature-independent terms. The additional symmetrized dipole variance per oscillator is $`2d_i^2(n_i-b_i)`$. Multiplying by the observation-point gradient of the real reflected field gives

```math
F(t)=\rho\sum_i K_i(n_i-b_i),\qquad
 K_i=\frac{3M u_i g_i^0}{2c}\operatorname{Re}f'(x_i).
```

The gradient differentiates the observation coordinate at fixed source. The factor is $`\omega_i/c`$, not twice this from moving source and observer together. Occupations are effectively frozen over a light round trip. Both this calculation and the equilibrium comparison hold the linear optical susceptibility fixed.

## Step response

A cubic anharmonic term converts one high quantum into two low quanta in distinct modes. In a well-mixed large group, Golden Rule forward and reverse Bose factors give the per-mode net conversion

```math
I=\Lambda[n_h(1+n_l)^2-(1+n_h)n_l^2]
   =\Lambda[n_h(1+2n_l)-n_l^2].
```

For example one can realize this mean occupation equation by coupling every high mode to random pairs of low modes, with the total Golden Rule weight per high mode fixed at $`\Lambda`$. The population description neglects connected correlations between individual modes and absorbs pair-counting factors into $`\Lambda`$. The evolution is

```math
\dot n_l=g_l(b_l-n_l)+2I,\qquad
 \dot n_h=g_h(b_h-n_h)-I+P(t)/(M u_h).
```

Radiative exchange includes stimulated absorption from the surroundings. The conversion conserves energy and satisfies detailed balance at any common temperature. Prepare the steady state with absorbed optical heating $`P=30`$ pW feeding the high group, then switch that heating off at $`t=0`$ while keeping the trap fixed. Solve the initial steady state by substituting $`n_l=b_l+2I/g_l`$, $`n_h=b_h+(P/(M u_h)-I)/g_h`$ into the conversion law. The resulting residual is a concave quadratic in $`I`$, positive at zero and negative at $`P/(M u_h)`$ for $`\Lambda>0`$, so this root is unique. The trajectories stay at or above bath occupations. At either lower face the conversion term points inward. Excess energy decreases at least exponentially at rate $`\min g_i`$ after shutoff.

At every time put $`S=n_l+2n_h`$. The thermal occupations at **exactly the same energy** are

```math
n_l^*=\frac{2S-1+\sqrt{(1-2S)^2+16S}}8,\qquad
 n_h^*=\frac{(n_l^*)^2}{1+2n_l^*},\qquad
 T_E=\frac{u_l}{k_B\log(1+1/n_l^*)}.
```

The discrepancy is particularly simple,

```math
F-F_E=\rho(K_h-2K_l)(n_h-n_h^*).
```

A single temperature therefore works for nonthermal populations at blind distances where $`K_h=2K_l`$, or when exchange is sufficiently fast. At fixed $`S`$, the derivative of $`I/\Lambda`$ with respect to $`n_h`$ is $`1+6n_l-4n_h`$. At the equilibrium root it is positive and at least one. This fast restoring channel explains the approach to the thermal result.

## Signal size

At $`z=5`$ micrometers the radiative rates are 4.233 and 51.515 per second, with $`K_l=-9.560`$ and $`K_h=158.493`$ zeptonewtons per mean occupation. For $`\Lambda=1`$ per second, integration gives

|time (ms)|$`n_l`$|$`n_h`$|$`T_E`$ (K)|$`F`$ (zN)|$`F_E`$ (zN)|
|---:|---:|---:|---:|---:|---:|
|0|.12128|.09092|477.1|10.555|2.801|
|5|.12115|.07100|450.3|8.031|2.143|
|20|.11970|.03493|396.3|3.469|1.067|
|50|.11495|.01116|352.6|.491|.446|
|100|.10698|.00543|334.5|−.175|.257|
|200|.09523|.00494|321.9|−.147|.148|

The faster radiating band empties first, leaving the slow one dominant. A 5 K upward error in $`T_E`$ changes the thermal prediction by at most .131 zN on the sampled trajectory. At 7.5 and 10 micrometers the largest absolute deviations at this conversion rate are 4.07 and 3.20 zN.

## A conditional detectability test

Use a small modulation of the infrared amplitude $`\rho+.15\cos(\Omega_d t)`$ around the same mean. Assume that it leaves optical trapping unchanged. Choose a carrier well above the relaxation rates, for example 12 kHz for the slow-exchange cases. Population dynamics then uses the mean damping to leading order in the ratio of kinetic to modulation frequencies. The demodulated difference has carrier amplitude $`.15(F-F_E)/\rho`$. At higher rates the estimates below use the fast-modulation limit. With one-sided force amplitude noise $`S_F^{1/2}`$ approximately white near the carrier, a matched filter and $`m`$ independent repeats give

```math
{\rm SNR}^2\simeq \frac{m}{S_F}\left(\frac{.15}{\rho}\right)^2
       \int_0^\infty(F-F_E)^2\,dt .
```

The factor of two for a one-sided spectrum cancels the carrier mean square. Adopt the **projected** shot-noise scale $`0.4`$ zN per square root Hz in Agrenius et al., as a sensitivity target. Assume the energy trace is separately calibrated, for instance through band-resolved radiated power and known cooling rates, and systematic errors are below the desired discrepancy.

|$`\Lambda`$ per second|peak absolute deviation at 5 micrometers (zN)|single-shot SNR|repeats for SNR 5|
|---:|---:|---:|---:|
|0|9.051|.431|135|
|1|7.754|.346|209|
|10|2.564|.301|277|
|100|.754|.0782|4089|
|1000|.0965|.00892|about 314000|
|10000|.0100|.000905|about 31 million|

At ten times the assumed amplitude noise the repetition counts increase a hundredfold. The slow-exchange regime has a measurable signal under the stated assumptions. Very rapid internal thermalization effectively removes it. Material-specific exchange rates, thermometry, mirror modulation and technical noise are needed to decide where an actual levitated sample lies.

[The check](check.py) verifies the kernel derivative by differencing, solves the two kinetic equations with a stiff integrator and checks the equal-energy identity pointwise. Signal integration extends through twelve slow radiative lifetimes.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
