# From footpoint covariance through a reflecting layer to a spatial 1/e slab scale

PC-4225 · [Physical mechanism setting the inner-boundary parallel ('slab') turbulence correlation scale near the solar corona](https://openrsi.foundation/openrsi-physics/commons/p/PC-004225/) · **full solution**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The length is set by a first crossing of the transmitted temporal covariance in travel-time coordinates. A closed multiple-reflection law predicts both shortening and lengthening. For a 60 s footpoint time and 100 s round trip, signed returns of −0.6, zero and +0.6 give 37.29, 60 and 214.50 s respectively. The same crossing predicts a spatial length and spacecraft lag farther out, with an explicit correction for outward wave propagation.

Model prediction for an isolated outward slab and independently specified atmospheric transfer, with numerical examples, not a fit to a solar encounter. The quasi-2D part must be separated. Evolution by cascade or new reflected power in the wind can falsify the passive-transport prediction.

Predict the inner length and its relation to measurements along an open field line in a specified two-component transport model.

## Specify the generator and atmospheric transfer

Use arclength $s$ outward, inner boundary $s=0$. Take a statistically independent quasi-2D component with transverse structure, and a slab of transverse outward Alfvén fluctuations. Use the local rms at **each** endpoint in normalizing the equal-time covariance. Choose a footpoint velocity component $x$ with covariance $\sigma^2\exp(-|t|/\tau)$ and zero mean. The same result holds for a trace of equally filtered polarizations. $\tau$ is measured in the driver frame. Assume that the footpoint labels follow the same tube throughout.

A lower layer with one-way phase time $d/2=\int_{\rm layer}ds/v_A$ in a static medium, frequency-independent partial reflections at both ends and real amplitude survival $a$ per round trip gives the outgoing magnetic signal

$$
y(t)=C\sum_{j\ge0}q^j x(t-d/2-jd),\qquad q=a r_{\rm top}r_{\rm base},\quad |q|<1 .
$$

Here $C$ includes the nonzero upward transmission and velocity-to-field conversion. Reflection coefficients are for velocity. For a sharp jump of wave impedance $Z=\rho v_A$ in a straight tube, continuity of transverse velocity and traction gives $1+r=t$ and $Z_1(1-r)=Z_2t$. Thus $r_{\rm top}=(Z_1-Z_2)/(Z_1+Z_2)$. A prescribed **total** base velocity imposes upward amplitude $x$ minus returning amplitude, so $r_{\rm base}=-1$. A compliant or externally driven source has its own return coefficient. In particular a large drop in impedance with a prescribed base velocity favors a negative echo. A pure transit delay alone cancels from every normalized covariance.

## Predict the crossing, including echoes

Collect all pairs of paths with a fixed difference in bounce number. Their sum is $q^{|j|}/(1-q^2)$ for difference $j$. Put $b=q e^{-d/\tau}$. The normalized result and the relevant time are

$$
F(t)=\frac{1-b}{1+b}\sum_{j\in\mathbb Z}q^{|j|}e^{-|t-jd|/\tau},
\qquad t_e=\inf\{t>0:F(t)\le e^{-1}\}.
$$

Absolute summability gives continuity and decay to zero. On $md\le t\le(m+1)d$, $F=A e^{-(t-md)/\tau}+B e^{(t-md)/\tau}$. Obtain $A,B$ from the two endpoint values by a two-by-two solve. With $w=e^{(t-md)/\tau}$ take the first root of $B w^2-w/e+A=0$ in the interval, including the linear case. Searching only for sign changes at echo times can miss the first dip. There is a dimensionless prediction $t_e/\tau=f(q,d/\tau)$. For fixed $|q|<1$ both $d/\tau\to0$ and $d/\tau\to\infty$ give $t_e/\tau\to1$ by uniform convergence near the first crossing and on preceding compact intervals. Intermediate returns need not preserve the input scale.

For a measured spectrum $S_x$ and a stratified linear wave calculation replace $F$ by the cosine transform of $S_x|H|^2$ divided by its zero-lag value. Here $H$ maps the driver to the slab magnetic field. This admits chromospheric damping and frequency-dependent reflection. Knowing only a single correlation time cannot determine the output for general spectra.

## Propagate a prediction to a measurement

For outward speed $c(s)=U_\parallel(s)+v_A(s)>0$ prescribe non-dispersive transport of $b_s/A(s)$ along characteristics, where $A>0$ is the deterministic expansion and wave-action factor. This is the passive, outward-dominated approximation above the filter. Then $b_s(t)=A(s)y(t-\int_0^s ds'/c(s'))$. In particular

$$
\int_s^{s+L_\parallel(s)}\frac{ds'}{c(s')}=t_e,\qquad
L_\parallel(s)\simeq c(s)t_e
$$

when the speed varies little over a correlation length. Use the integral if it does not. This gives a direct test with simultaneous pairs along a tube. For a spacecraft moving along the tube use the first lag for which $|\Delta t-\int_{s(t)}^{s(t+\Delta t)}ds'/c(s')|=t_e$. Locally this is $t_e/|1-V_{{\rm sc},\parallel}/c|$. A comoving probe has no finite decorrelation time in the ideal transport limit. A conversion using just bulk flow can seriously underestimate the slab length in sub-Alfvénic wind.

For example, take $c(s)=800(1+s/H)$ km/s near the base with $H=200$ Mm and $s$ and $H$ in the same length units. Then $L_\parallel(0)=H[\exp(c(0)t_e/H)-1]$. For the three returns quoted above this gives 32.17, 54.25 and 271.68 Mm if this profile extends across the respective length. In a locally uniform outer segment at 650 km/s these become 24.24, 39.00 and 139.42 Mm. These are synthetic inputs. For actual testing, specify the atmospheric profile and driving covariance independently, project out the transverse component using directional or multipoint data and check outward dominance. Compare the **whole** covariance in travel time, including dips near multiples of $d$. Even an independent fraction $f$ of nearly constant quasi-2D variance along the field shifts the measured function to $f+(1-f)F$ and can remove the crossing. A systematic loss of echoes or of travel-time collapse after this separation tests the assumed negligible nonlinear evolution.

## Verification

Run python3 echo.py with SciPy. A piecewise search with geometric tail summation and an interior extremum check is compared with a direct 1001-term sum for seven cases. A separate 2048-point scan checks for earlier dips. The no-return case gives the driver time exactly.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 echo.py`.

## Sources

[Official statement for PC-4225](https://openrsi.foundation/openrsi-physics/commons/p/PC-004225/)

- [Problem context, Parker Solar Probe review](https://arxiv.org/abs/2301.02727)
- [Reflection, transmission and heating of torsional waves](https://iopscience.iop.org/article/10.3847/1538-4357/aa6d7f)
- [Sub-Alfvénic coronal hole stream observations](https://doi.org/10.3847/2041-8213/aeaae2)
