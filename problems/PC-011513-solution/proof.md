# Sliding pumps phonons and electrons through different rates

A small phonon energy relative to the electronic energy scale at the same momentum does not by itself give a small ratio of currents. Below I compute the two currents and the work split in a moving-reservoir model. The phonons have their own driven dynamics and the electronic occupation and phonon number can be correlated. I distinguish work at the mechanical input from heat deposited in the lattice.

## Model and scope

Consider independent interface patches. In the frame of a surface level on solid A the level has occupation $`x=0,1`$, energy $`E`$ relative to the common chemical potential and a soft mode of energy $`u=\hbar Qv_{\rm ph}`$ with occupation $`n`$. A labelling sign $`\sigma=\pm1`$ selects the momentum channel at the moving B interface. Work per positive transfer of that momentum is $`D=\sigma\hbar Q V_s`$. Use a pair of equally weighted, independent patches with opposite momentum selection. There is no net imposed electrical bias. The level can be on B instead, interchanging the labels and the sign of the measured **charge** transfer. The same calculation gives its current. The two patch densities, energies and tunneling rates need not be equal.

Here is one microscopic weak-coupling realization. Couple a surface creation operator to annihilation in the stationary fermion bath and to annihilation in the moving one. On the moving side include a hopping term linear in the mode displacement, proportional to $`b+b^\dagger`$, in addition to the direct amplitude. Use a sliding Fourier harmonic $`e^{-iDt/\hbar}`$ on the forward moving-side operators, with conjugate harmonic on the reverse. A separate bath of surface fluctuations on the moving body drives $`b^\dagger`$ with the same harmonic. A stationary Ohmic bath damps the mode. Patches are localized so the contact can take residual momentum. The energy $`D`$ is assigned once per moving-side jump even if it also changes the internal phonon number.

Assume broad electronic bands, independent reservoir channels, a secular population limit and equal inverse temperatures $`\beta`$. Write $`f(z)=1/(1+e^{\beta z})`$. The Golden Rule gives the following rate pairs, forward to the right and backward to the left, in states $`(x,n)`$.

|transition|forward|backward|
|---|---:|---:|
|$`(0,n)\leftrightarrow(1,n)`$ via A|$`l f(E)`$|$`l[1-f(E)]`$|
|same via B directly|$`t f(E-D)`$|$`t[1-f(E-D)]`$|
|$`(0,n)\leftrightarrow(1,n+s)`$ via B, $`s=\pm1`$|$`a m_s f(E+su-D)`$|$`a m_s[1-f(E+su-D)]`$|

Here $`m_+=n+1`$, $`m_-=n`$. Invalid occupations are omitted. The mode matrix element and the reservoir energy conservation condition give these sidebands. $`l,t,a`$ are proportional to squared hopping amplitudes times densities of states. For example a displacement-dependent hopping $`t_{\rm amp}+t'_{\rm amp}X`$ gives $`a/t=|t'_{\rm amp}X_{\rm zp}/t_{\rm amp}|^2`$ at constant density of states.

For mode creation and destruction without electron transfer take

```math
B(z)=z/(\exp(\beta z)-1),\qquad B(0)=1/\beta,
```


```math
(x,n)\leftrightarrow(x,n+1):
 \quad (n+1)g_i B(u-D_i),\quad(n+1)g_i B(D_i-u)
```

for baths $`i=0,p`$ with $`D_0=0,D_p=D`$. These positive rates follow from an Ohmic spectrum and the shifted KMS ratio $`\exp[-\beta(u-D_i)]`$. The moving bath contributes damping $`g_p(u-D)`$, negative above the sound speed in the forward channel. Even below that threshold it drives an occupation different from equilibrium. For $`a=0`$ the exact mean occupation is

```math
\langle n\rangle=\frac{g_0 B(u)+g_p B(u-D)}{g_0u+g_p(u-D)}
```

when the denominator is positive. With assisted hopping I solve the joint stationary equation. In particular I do not assign an effective phonon temperature.

## Currents and energy balance

Let $`\pi_{xn}`$ solve the continuous-time stationary master equation with the rates above. A channel current means the sum over its edges of forward rate times starting probability minus reverse rate times ending probability. Call the four particle currents $`J_L,J_d,J_-,J_+`$ and the two mode currents $`I_0,I_p`$. All of these are functions of the speed and the listed parameters alone. Conservation gives

```math
J_L+J_d+J_-+J_+=0,\qquad I_0+I_p-J_-+J_+=0 .
```

The assisted/direct ratio is $`\sum(J_-+J_+)/\sum J_d`$ for the chosen patch population. Use signed charge weights, including the opposite sign for levels on the other solid, for a net charge measurement. The ratio is undefined at cancellation. With $`a=0`$ the single-patch direct result reduces to $`lt[f(E-D)-f(E)]/(l+t)`$.

The three mechanical input powers are

```math
P_p=\sum D I_p,\quad P_d=\sum D J_d,\quad
 P_a=\sum D(J_-+J_+),\qquad P=P_p+P_d+P_a .
```

Report each divided by $`P`$. Thus the generator and direct-current shares are unambiguous even when mixed processes matter. Grouping every phonon-involving input together gives $`1-P_d/P`$. Opposite surface assignments add their powers, even when their measured currents cancel.

For the **heat** split, the two pure mode reservoirs receive $`-u I_0-(u-D)I_p`$ per patch. The electron reservoirs receive

```math
-EJ_L-(E-D)J_d-\sum_{s=\pm1}(E+su-D)J_s.
```

These expressions sum to the mechanical input by the two conservation laws. The heat entering just the stationary phonon bath is $`-uI_0`$. A sideband can move energy between reservoirs, so input and bath fractions can differ. Local detailed balance and stationarity imply $`\beta P\ge0`$ by summing each edge's net flux times its log forward/backward probability-flux ratio. Individual contributions can have either sign.

## Controlled numerical example

Use units $`u=1`$, $`\beta=1`$, $`E=1`$ and rates $`l=1,t=.3,g_0u=3,g_pu=.5`$ times a common weak rate. This rate can be made small relative to $`u/\hbar`$ without changing the ratios. The two momentum signs give $`D=\pm v`$, $`v=V_s/v_{\rm ph}`$. The table uses one pair of levels on A. $`J_a`$ denotes the combined assisted current. The last column is the fraction of $`J_a`$ removed in a control where the mode generator has $`D_p=0`$ while the electronic shifts and back-action remain on.

| $`v`$ | $`a`$ | $`J_a/J_d`$ | $`P_p/P`$ | $`P_d/P`$ | $`P_a/P`$ | generator effect on $`J_a`$ |
|---:|---:|---:|---:|---:|---:|---:|
|.001|.004|.0295|.8951|.1023|.00253|.4764|
|.001|.04|.2852|.8809|.0958|.02334|.4523|
|.001|.4|2.183|.8051|.0604|.13445|.2940|
|.5|.04|.2928|.8825|.0943|.02321|.4540|
|1|.04|.3165|.8873|.0898|.02286|.4609|
|1.5|.04|.3587|.8951|.0825|.02235|.4762|

For example at $`v=.1,a=.04`$, the computed means $`\langle n\rangle`$ are .5953 and .5692. The stationary phonon bath gets .1972 of the power. The direct and assisted particle currents are .00019649 and .00005609 in common rate units. With assisted hopping switched off the direct current is .00020943. The extra process both contributes a new current and changes the old one. The two signs cancel the linear-in-speed term in their summed particle current. They add at order $`v^2`$ in mechanical dissipation.

The small-speed examples can have $`v_{\rm ph}/v_F=10^{-3}`$ and $`V_s=1`$ m/s for $`v_{\rm ph}=1000`$ m/s. The electronic energy change $`\hbar Q v_F`$ for a specified ballistic longitudinal momentum change then exceeds $`u`$ by a factor of 1000. It is **not** a lower bound on the energy mismatch of two tunneling states in broad reservoirs at a localized surface. The Golden Rule samples near-resonant states at $`E+su-D`$. The assisted matrix element, electronic phase space and occupation all enter. Thus the energy-ratio argument alone fails in this controlled model. Small assisted coupling can justify neglect, and momentum-selective clean interfaces with suppressed spectral weight can give different results. Numerical shares are predictions for these parameters, not inferred values for a particular real contact.

## Controlling the phonon ladder

Let $`A`$ be the maximum upward rate divided by $`n+1`$ over the two electronic occupations, and $`B_*`$ the minimum downward rate divided by $`n`$ for $`n>0`$. In the tested cases $`z=A/B_*<1`$. The drift of $`n`$ is negative outside a finite set, giving positive recurrence for this irreducible linear-rate chain. Flux balance across each level cut gives $`\Pr(n)\le z^n`$. Beyond this stability regime one may need anharmonic saturation.

[The check](check.py) reflects the chain at $`n=K`$ but evaluates the original observables there. For each observable $`g`$ solve $`Q_K h=g-\bar g_K`$ with a constant-fixing condition. Summing over the infinite stationary law up to $`K`$ leaves a boundary flux times differences of the two values of $`h`$ at level $`K`$, since total upward and downward fluxes there agree. If $`|g-\bar g_K|\le c_0+c_1 n`$, the total error is at most

```math
(K+1)A z^K\operatorname{osc} h(K)
 +\frac{z^{K+1}}{1-z}\left[c_0+c_1(K+1+z/(1-z))\right].
```

The first term compares the reflected and infinite generators, the second bounds the discarded tail. This truncation estimate ignores floating-point error. With $`K=100`$ the estimated allowance for the main raw observables is below $`10^{-28}`$. Changing to 180 shifts them by at most about $`10^{-11}`$. The code checks both conservation laws and the independent heat balance. The first numerical block for each $`a`$ prints $`v,J_d,J_a,J_a/J_d`$, the three powers and fractions, stationary phonon heat fraction and two mean occupations. The final blocks include the driven-generator control and its fractional effect on total current.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
