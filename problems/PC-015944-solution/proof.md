# Loss thresholds, vacuum emission and rotating split vortices in matched polariton disks

**Partial result.** Splitting need not destroy the bright field. At the same loss, the drive offset changes the outcome even when the linear mode still grows.

There is no unique growth rate set by the circulation alone. In a coherently sustained disk, finite radial mode spacing makes it possible to switch instability on and off even at fixed loss. Here is a quantitative example and a prescription for different disks. The vacuum calculation concerns linear growth before saturation. For the nonlinear stage I give seeded mean-field trajectories.

## Model and exact background

Consider one polarization, positive effective mass $`M`$, local repulsive interaction $`g>0`$, homogeneous Markov photon leakage and no dark reservoir. Take energy unit $`\mu`$, time unit $`\hbar/\mu`$, length unit $`\hbar/\sqrt{M\mu}`$ and field unit $`\sqrt{\mu/g}`$. In the laser frame on $`0<r<R`$ use regularity at zero, a reflecting Neumann wall at $`R`$ and



```math
i\partial_t\psi=[-\nabla^2/2-1+b+|\psi|^2-i\gamma]\psi+
 (-b+i\gamma)f(r)e^{iL\phi}.
```



$`\gamma`$ is the **amplitude** loss, so the lifetime for density is $`1/(2\gamma)`$. Use $`L=3`$, $`R=13`$, $`b=0.001`$. Match the coherent pump to the positive radial solution of



```math
(T_L+f^2-1)f=0,\qquad T_j=-\tfrac1{2r}\partial_r r\partial_r+j^2/(2r^2).
```



Then $`\psi_0=f e^{iL\phi}`$ is stationary, including phase, without inward flow. The positive solution exists here by minimizing the defocusing energy in that angular sector. The trial $`r^L`$ has Rayleigh quotient $`L(L+1)/R^2<1`$ in the form domain, and the nonzero minimizer can be chosen positive in the interior. The pump is retuned in each loss or radius comparison to keep this construction. For instance $`\mu=1`$ meV gives density lifetimes about 82 and 13 ps for the two losses below. The design targets the phenomenon in [the polariton proposal, arXiv:2311.01392](https://arxiv.org/abs/2311.01392) and [the stabilized-vortex experiment](https://arxiv.org/abs/2507.14539), without fitting that device.

The azimuthal speed is $`L/r`$ and radial speed vanishes. In the local gapless hydrodynamic estimate the sound speed is $`f`$, hence a supersonic core without a radial horizon. The small coherent pinning and strong core gradients make the **mode energy** test below more meaningful than a local sound cone here.

## Which modes grow?

Use a perturbation with azimuthal components $`L+m,L-m`$ and time convention $`e^{-i\omega t}`$ on the particle and conjugated partner. Write $`A_j=T_j-1+b+2f^2`$. The Bogoliubov generator is $`B_m-i\gamma`$ with



```math
B_m=\begin{pmatrix}
 A_{L+m} & f^2\\ -f^2 & -A_{L-m}
 \end{pmatrix}.
```



The sign of $`[v,v]=\|u\|^2-\|v_h\|^2`$ for $`v=(u,v_h)`$ determines the sign of energy at positive real eigenfrequency of $`B_m`$. Indeed its Hessian is $`\sigma_z B_m`$. The weighted scalar operator $`T_L-1+f^2`$ is nonnegative by the positive zero mode (equivalently the ground-state transform). For $`|m|\ge 2L`$ each diagonal kinetic energy is at least $`T_L`$ in form sense. The rest after subtracting these nonnegative scalar forms is $`b\,1+f^2\left(\begin{smallmatrix}1&1\\1&1\end{smallmatrix}\right)`$, strictly positive. A nonreal eigenmode would have both zero indefinite norm and zero Hessian form, impossible. The same holds for $`m=0`$. Negative $`m`$ give the particle-hole partners.

At the reference $`R=13,b=.001`$, solving **all radial eigenvalues** at $`0\le m<6`$ on four grids gives just one growing pair before loss, in $`m=\pm2`$. For $`m=2`$ the values of $`(\operatorname{Re}\omega,\operatorname{Im}\omega+\gamma)`$ are

| radial cells | frequency | bare growth |
|---:|---:|---:|
|52|.287461|.017321|
|78|.287125|.017298|
|104|.287008|.017288|
|156|.286924|.017281|

At $`\gamma=.004`$ the amplitude exponent is about $`+.01328`$, and at $`.025`$ it is $`-.00772`$. Thus the former case amplifies sidebands of angular momenta 5 and 1, the latter suppresses them.

There are two checks that this is an ergoregion instability.

* With 156 cells at $`R=11`$ the nearby real frequencies .29383 and .33877 have indefinite norms −.347 and +.190 at unit Euclidean norm. They move together at $`R=11.5`$, leave the real axis by $`R=12`$ and have separated again at $`R=15`$. This also illustrates why the answer depends on confinement.
* At $`R=13`$ the growing eigenvector has norm contribution −.175 from $`r<4`$ and +.175 outside. The total must vanish by self-adjointness in the indefinite metric. This shows where the compensating signs are located. No gain medium or central sink is used. For the conservative counterpart see [Giacomelli and Carusotto](https://doi.org/10.1103/PhysRevResearch.2.033139).

## Spontaneous output, including the unstable side

Prepare the bright vortex as a coherent field at $`t=0`$ (bare fluctuations in vacuum), use vacuum input and collect the entire radial channel with angular momentum $`L+m`$. Subtract coherent light. In canonically normalized radial coordinates write the particle-hole block of the retarded **propagator** as



```math
K(s)=\left[e^{(-iB_m-\gamma)s}\right]_{ph},\qquad
 X_\tau(\omega)=\int_0^\tau e^{i\omega s}K(s)\,ds.
```



For a rectangular gate $`[0,T]`$, sum the normally ordered occupation in modes $`T^{-1/2}\int_0^T e^{i\omega t}a_{\rm out}(t)\,dt`$ over radial channels. The answer is



```math
S_T(\omega)=\frac{2\gamma}{T}
 \left[\|X_T\|_F^2+2\gamma\int_0^T\|X_\tau\|_F^2\,d\tau\right].
```



In fact $`a_{\rm out}=a_{\rm in}-\sqrt{2\gamma}\,a`$. Only creation terms contribute in vacuum. The initial intracavity partner gives the first term, and the input partner entering at $`t'`$ with amplitude $`\sqrt{2\gamma}`$ supplies a response of duration $`T-t'`$, independent at different $`t'`$. This accounts for distributed seeding as well as the initial seed. With partial collection apply the collection map on the left of $`X`$. For independent additional vacuum losses use total loss in propagation and injection and collected loss for the outside prefactor.

For a stable vortex $`S_\infty=4\gamma^2\|[(\omega+i\gamma-B_m)^{-1}]_{ph}\|_F^2`$. This formula cannot be continued across threshold as a steady spectrum. For an isolated dominant growing pole of $`B_m`$ at $`\Omega+i\alpha`$, define $`\lambda=\alpha-\gamma>0`$, $`\delta=\omega-\Omega`$, and let $`C`$ be the particle-hole block of its spectral projector. The pole contributes $`C(e^{(\lambda+i\delta)T}-1)/(\lambda+i\delta)`$ to $`X_T`$. Thus the leading spectrum grows as



```math
\frac{2\gamma}{T}\left(1+\frac{\gamma}{\lambda}\right)
 \frac{e^{2\lambda T}\|C\|_F^2}{\lambda^2+\delta^2}.
```



The large-$`T`$ expression is an asymptotic of the **linear theory**. It requires a window where $`\lambda T`$ is large but fluctuations are still small. The exact gate formula remains usable for shorter windows. In a radial momentum image every projection coupling to the pole has the same center, modulated in strength by its radial form factor. This gives a flat spectral feature, not necessarily a flat maximum in the presence of other peaks. Particle-hole symmetry produces the companion at opposite offset in $`L-m`$.

Here are values from the full $`m=2`$ matrix, with $`\Omega`$ the bare real part at that mesh. Units are photons per normalized time mode, summed radially.

|gate|$`\delta=-.05`$|$`-.02`$|0|$`+.02`$|$`+.05`$|
|---:|---:|---:|---:|---:|---:|
|60|1.47|2.73|3.05|2.75|1.54|
|120|1.24|9.56|15.3|10.6|1.36|
|180|6.29|28.4|65.6|30.7|6.20|
|240|18.6|91.8|272|93.4|18.8|
|stable CW|3.69|13.1|92.4|15.2|3.30|

Finite gates use $`\gamma=.004`$, the CW row $`.025`$. The line's **gate dependence** distinguishes unstable growth from a bright stable resonance. The numbers assume large enough occupation of the classical vortex to allow linearization for the specified gate, achievable in the model by reducing $`g`$ at fixed $`\mu`$ and increasing density accordingly.

## Nonlinear fate of the bright vortex

Perturb by its growing mode, with the largest absolute hole-envelope amplitude .01 in field units and the particle partner from the same eigenvector. This represents a resolved growing seed, not a random vacuum trajectory. The arbitrary phase selects the splitting direction. In particular the lower angular harmonic behaves as $`r e^{i\phi}`$ near the center, against $`r^3 e^{3i\phi}`$ of the background. A small seed already unfolds the multiple zero into a central unit vortex and a nearby pair. Initially the pair radius scales as the square root of the growing amplitude, with orientation following half the mode phase advance up to a sign convention.

For $`R=13,b=.001,\gamma=.004`$ the full equation gives the following on the finer nonlinear mesh. The radius is read from a loop-winding change from 1 to 3. The plaquette count away from the innermost loop is two throughout these samples. Density means total population relative to the bright reference.

|time|perturbation norm / initial|pair radius|relative population|
|---:|---:|---:|---:|
|0|1|.33|1|
|120|4.94|.83|1.000|
|240|24.7|1.83|1.000|
|300|58.5|2.50|.997|
|360|146|3.00|.978|
|420|352|3.00|.660|
|480|289|3.33|.397|
|600|267|3.83|.153|

The linear gain prediction at time 120 is about 4.9. For this offset growth then leads to separated vortices and loss of the bright state. After this transition a large perturbation norm mostly indicates that the original background is gone. In an extended coarser run the population falls below .002 by 1200 and is near $`2\times10^{-5}`$ at 1800. At this offset the matched pump fails to keep the rearranged field bright. For example the exact population balance has source $`2\operatorname{Im}\int \psi^*F`$ from the complex pump $`F`$, which depends on phase locking and overlap. At $`\gamma=.025`$ with the matched pump, the same seed shrinks to .063 of its initial norm by 360 and total population stays near unity. Loss of spatial resolution of the merging cores does not imply an exact multiple zero at finite time.

## Reproduction and accuracy

[check.py](check.py) and [output](output.txt) supply the parameters, radius scans, convergence and spectrum. Use cell centers $`r_j=(j+1/2)R/N`$, radial flux differences with zero inner and outer face fluxes, weights proportional to $`r_j`$, and conjugate by $`\sqrt{r_j}`$ for Euclidean coordinates. Newton iteration obtains the nodeless background. For the spectra use both left and right eigenvectors via the full inverse basis. Each time dependence is integrated by the function $`(e^{aT}-1)/a`$, including products of exponentials. An independent resolvent evaluation tests the stable answer. The line-center gate predictions at 78 and 156 cells differ by less than 1%.

To keep the stationary field exactly, split off the local phase rotation generated by $`|\psi|^2-f^2`$. The remaining flow acts linearly on the perturbation with radial Hamiltonian $`T_{L+m}+f^2-1+b`$ and decay $`\gamma`$. Alternate half phase steps with Fourier angular decomposition and radial matrix propagation. Filter radial eigenvalues above $`1.75/\Delta t`$ in the latter step to suppress unresolved high-frequency split-step resonances. The cutoff grows on refinement. The pair-symmetric run uses half a turn after factoring out $`e^{iL\phi}`$. Coarse and fine resolutions in radial cells, full-turn equivalent angular nodes and step are $`(52,32,.06)`$ and $`(78,48,.04)`$. Both give radius 3 and population within .002 of .978 at time 360, and population within .004 of .153 at 600. A full-turn control with extra $`10^{-4} e^{-r^2/4}`$ in the laboratory spatial angular basis breaks the pair symmetry and again gives two off-axis defects and population .392 at 480 on the coarse grid.

These are numerical tests of the identified instability and nonlinear outcome. They do not certify every continuum eigenvalue or late vortex position. Details of the weak late field are sensitive to resolution. I make no claim of a unique nonlinear attractor, a universal final state across drives, or stationary vacuum emission from an exponentially growing background.

## Drive and size dependence

I retune both the detuning and pump as in the displayed evolution equation, leaving $`f`$ fixed at each radius. The amplitude loss is .004. In [modes.txt](modes.txt) each entry after $`(R,b,N)`$ is a triple for successive $`m=1,\ldots,5`$, giving the count with imaginary part above $`10^{-7}`$ **before loss**, the corresponding real frequency and the largest bare growth (zeros if absent). The table below lists **all** channels growing **after** loss on both $`N=6R`$ and $`10R`$ meshes for integer radii 11 through 20. The tested values of $`10^3 b`$ are $`1,2,3,4,5,6,8,10`$. Each list is discrete.

|radius|$`10^3 b`$ giving $`m=2`$|$`10^3 b`$ giving $`m=3`$|
|---|---|---|
|11|none|none|
|12|1, 2|none|
|13|1, 2, 3, 4, 5|none|
|14|1, 2, 3, 4, 5, 6, 8|none|
|15|4, 5, 6, 8, 10|1, 2, 3, 4, 5, 6|
|16|8, 10|none|
|17|10|none|
|18, 19, 20|none|none|

The $`m=3`$ pole at $`R=20,b=.001`$ has bare growth .00263 and .00209 respectively. It is **quenched**. At $`R=15`$ at the same offset the corresponding values .00633 and .00644 exceed loss. The only change of bare classification under mesh refinement occurs at $`R=15,b=.003,m=2`$ (zero to .00154). Neither value competes with loss. The $`m=3`$ growth there is about .00696. Finite confinement can admit two distinct growing angular channels simultaneously, as at $`R=15,b=.004`$.

At $`R=13`$ the fine scan gives $`m=2`$ bare rates .01728, .01619, .01454, .01213, .00837 in order for the five growing settings. It gives no complex pair at .006, .008 or .010 in any tested channel. Root finding for the maximum imaginary part of the $`m=2`$ block minus .004 in $`[.005,.006]`$ gives .005675, .005620 and .005605 on 78, 130 and 182 cells. This indicates a loss crossing around .0056. It is distinct from coalescence of the two real frequencies and is not a threshold for destruction of the bright population.

## A surviving split state rotates

[Long simulations](nonlinear.txt) at $`R=13`$ use the same growing seed and the offset-specific eigenvector. Here are the last measurements at time 4800 for 52 radial cells, 16 angles per half turn and step .03. The radius comes from the observed jump to winding 3, with radial spacing .25.

|$`b`$|population|off-axis charges counted by magnitude|pair radius|
|---:|---:|---:|---:|
|.001|.0000302|0|unresolved weak field|
|.002|1.0027|2|2.50|
|.003|1.0013|2|2.25|
|.004|1.0010|2|2.25|

At time 2400 the finer run (78, 24 half-turn angles, .02) and a symmetry-breaking full turn (52, 40 angles, .03, extra seed as above) both give population below .00004 for .001 and within .003 of unity with two off-axis defects at .002, .003 and .004. At intermediate offsets .0015, .0025, .0035, .0045 the half-turn coarse run also retains two defects at 2400, population within .004 of unity. These are trajectories with specified seeds and horizons. They do not identify a basin boundary.

Steady radii need not imply fixed azimuths. Factor out $`e^{iL\phi}`$ and let $`A_m(t)`$ be the remaining angular Fourier vectors including the radial square-root weights. For $`\Delta=1.2`$, estimate the angle from one harmonic and test **all** the others with no further fitting:


```math
\delta=-\tfrac12\arg\langle A_2(t),A_2(t+\Delta)\rangle,\quad
 E^2=\frac{\sum_m\|A_m(t+\Delta)-e^{-im\delta} A_m(t)\|^2}{\|\psi_0\|^2}.
```


Here the norm of the reference uses the same Fourier conventions. $`E_0`$ denotes the error with zero shift. The rate uses the small principal increment, resolving the slow rotation modulo $`\pi`$ per step. [orbit.py](orbit.py) repeats all three grid and symmetry choices up to 4800, with 200 increments per run over the final 240. Extrema over **all three** runs are in [orbits.txt](orbits.txt).

|$`b`$|range of $`\delta/\Delta`$|upper bound on sampled $`E`$|lower bound on sampled $`E_0`$|
|---:|---:|---:|---:|
|.002|.13770–.13975|.00234|.0784|
|.003|.14098–.14100|.00000471|.0788|
|.004|.14323–.14324|.00000063|.0670|

Thus the .003 and .004 fields are very close to rotating waves on this window. The .002 case still shows modulation. As an independent check use $`D=-i\partial_\phi-L`$ and $`K=\langle\psi,D\psi\rangle/\|\psi_0\|^2`$. The pump lies in the kernel of $`D`$, the radial and kinetic operators commute with it, and the interaction torque integrates to zero as a total azimuthal derivative of the density squared. Hence $`\dot K=-2\gamma K`$ exactly in the continuum. Monitoring deviations from this law every 1.2 units throughout the three runs per offset gives maxima below .00035, .0000011 and $`10^{-9}`$, respectively. This check is sensitive to angular aliasing and mode filtering. It does not by itself imply convergence to a rotating solution. The finite-gate vacuum spectrum above describes the **initial linear stage**, with no prediction of the quantum emission after this nonlinear rearrangement.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
