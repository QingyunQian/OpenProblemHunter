# Zeeman-odd harmonic contrast at Rashba strip walls with and without superconductivity

The final section gives new normal and trivial controls on the strip and torus. The earlier coarse-grid enhancement and bulk-dominance claims remain withdrawn.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9824#issuecomment-8119218874) identified the normal-state contrast and requested the matched controls reproduced below.

For a specified finite cylinder with two hard walls and a rigid induced gap, the equal-fluence circular yields are **below one percent** of $`x`$-linear for harmonics 3 and 5. For positive Zeeman field the counterclockwise drive is brighter than the clockwise drive. Reversing the field reverses both the edge propagation and the yield ordering. Most of the **absolute difference** in this example arises on introducing the walls relative to a matched finite torus. The contribution of the initially occupied in-gap states alone is quite different, as shown below. The sign is shared by normal and trivial controls and does not by itself read out edge propagation.

I withdraw the previous inference of bulk dominance and peak-field enhancement from the coarse square lattice. The fixed-parameter spacing test below reproduces the problem with that inference. The main comparison now uses the continuum Hamiltonian directly.

## 1. Hamiltonian, scale and chirality

In electron and time-reversed hole coordinates write $`\tau`$ for Nambu and $`\sigma`$ for spin matrices. In units of length $`a_*=5`$ nm, energy $`t_*=20`$ meV and time $`\hbar/t_*`$ choose


```math
H=\tau_z[(\mathbf p+\tau_z\mathbf A)^2-\mu+
 u((p_y+\tau_z A_y)\sigma_x-(p_x+\tau_z A_x)\sigma_y)]
 +B\sigma_z+\Delta\tau_x .
```


Here $`\mathbf p=-i\nabla`$, $`\mathbf A=e a_*\mathbf A_{\rm phys}/\hbar`$ with $`e>0`$, $`\mu=.10,\ u=.9,\ B=.55,\ \Delta=.25`$. Take antiperiodic circumference $`L=48`$ in $`x`$ and Dirichlet boundaries at $`y=0,H_y=20`$. A torus with periodic $`y`$ is the finite no-wall control. The frequency and field conventions are given below. The length unit is fixed, independent of spatial discretization. This is the electronic short-pulse response to a uniform field in temporal gauge with a stiff proximity parent. The gap is real in this gauge. I omit orbital magnetic fields, parent emission and heating, self-consistent gap suppression, dissipation and electromagnetic back-reaction.

For $`\xi=p^2-\mu`$ and $`g=up`$ the lower squared bulk energy is $`\xi^2+g^2+B^2+\Delta^2-2\sqrt{B^2(\xi^2+\Delta^2)+\xi^2g^2}`$. The determinant $`(\xi^2+\Delta^2-B^2-g^2)^2+4\Delta^2g^2`$ permits just one closing as $`B`$ increases from zero, at $`p=0,\ B=\sqrt{\mu^2+\Delta^2}`$. The spin-flip matrix element projected onto the two crossing states has magnitude $`u\Delta p/\sqrt{\mu^2+\Delta^2}`$ to first order. This is one massive Dirac inversion from the time-reversal invariant phase, with constant large-momentum projector, hence the chiral regime. On $`0\le p\le3`$ radial spacing .001 gives minimum .21895 and the operator derivative bound $`2p+u`$ gives a lower estimate .21549. Beyond 3 the bound $`p^2-\mu-up-|B|-\Delta`$ suffices.

On the hard-wall sine basis with 72 transverse modes the top occupied energies at $`p_x=.05,.10,.20`$ are $`-.02061,-.04059,-.07830`$, localized near the lower wall with mean $`y`$ about 3.1. At $`-.10`$ the occupied level is instead near the upper wall, mean $`y=16.88`$. This identifies the lower-edge propagation toward negative $`x`$ at positive $`B`$. These diagnostic momenta are continuous. The drive calculation uses only the allowed finite momenta.

## 2. The drive and emitted spectrum

Write $`x=\omega t`$, $`\omega=5`$, and $`C=6`$ cycles. For $`0\le x\le2\pi C`$ use


```math
w=\sin^2(x/2C),\qquad A=A_0 w(a_x\cos x,a_y\sin x),\qquad A_0=0.8 .
```


The photon energy is 100 meV, wavelength about 12.4 microns. The peak field scale $`\hbar\omega_{\rm phys} A_0/(ea_*)`$ is 16 MV/m. The momentum excursion is substantial on the populated part of the band. The linear reference uses $`(a_x,a_y)=(1,0)`$, and $`+`$ denotes counterclockwise rotation of the two components.

* Equal incident fluence in a common impedance uses $`(1,\pm1)/\sqrt2`$. Indeed the two carrier quadratures have exactly equal integrated squared derivatives for this integer-cycle window by Fourier orthogonality.
* Equal peak vector potential uses $`(1,\pm1)`$. This doubles the integrated intensity.
* Equal peak electric field uses $`(p,\pm p)`$ where $`p=\max_x |(w\cos x)'|`$. For the circle the maximum of $`\sqrt{w^2+(w')^2}`$ is one. For the linear wave the extrema nearest the envelope center are largest by periodicity of the carrier and the decreasing envelope of the derivative amplitude away from center. More explicitly, outside the central two half-cycles the derivative amplitude is bounded by its envelope at distance $`\pi`$ from center, smaller than the value already reached at distance $`\pi/2`$. The original lattice calculation maximized on the first half-cycle to the right. Time reflection gives the other one.

At zero temperature evolve the negative-energy states, $`i\dot U=H(t)U`$. The area-normalized current is


```math
J_\alpha=-\frac{1}{2LH_y}\sum_{p_x}\mathrm{Tr}
 [(\rho_{\rm occ}(t)-P_h)\,\partial_{A_\alpha}H(t)] .
```


The factor half removes Nambu doubling. $`P_h`$ is the filled-hole, empty-electron reference, needed for normal ordering at a continuum cutoff. It supplies the trace of the hole block at the instantaneous field. In particular, the diamagnetic current counts electrons instead of the number of retained basis states. The derivative vertices are $`2p_x+2\tau_z A_x-u\sigma_y`$ and $`2p_y+2\tau_z A_y+u\sigma_x`$. Both spin and kinetic terms enter.

For radiation along the normal in the coherent, uniform-drive limit, take both transverse components. The intensity is proportional to squared frequency times squared Fourier current. For $`z=J_x+iJ_y`$ let $`z_k`$ be its discrete Fourier transform over the pulse with window $`w^2`$, normalized by the sum of the window. The dimensionless harmonic yield used here is


```math
Y_h=\sum_{|k-hC|< C/2}\left(\frac{k}{C}\right)^2
              \frac{|z_k|^2+|z_{-k}|^2}{2}.
```


Taking both signs avoids confusing the emitted helicity with the incident one. Common radiation and area factors cancel in the ratios. The smooth window suppresses truncation of residual currents. This observable is the in-pulse yield, without assumptions about a late-time relaxation tail.

## 3. Why spacing changes the answer

The square-lattice check uses dispersion $`m^2[4-2\cos(p_x/m)-2\cos(p_y/m)]`$ and Rashba coefficient $`mu`$ multiplying the corresponding sines, with phase $`\mathbf A/m`$. Here $`m`$ is the inverse spacing in reference units. In hopping units $`\mu,B,\Delta,\omega`$ all scale by $`m^{-2}`$ and $`u`$ by $`m^{-1}`$. The circumference contains $`48m`$ sites. There are $`20m-1`$ interior rows for the open strip and $`20m`$ on the torus. Differentiate with respect to physical dimensionless $`A`$ and divide by the fixed area, giving the factor $`m/(48\cdot20)`$ after differentiating in hopping and lattice-phase units.

|$`m`$|hard walls $`Y_3^+/Y_3^x`$|hard walls $`Y_3^-/Y_3^x`$|torus +|torus −|
|--:|--:|--:|--:|--:|
|1|.396|.155|.401|.157|
|2|.581|.216|.562|.210|
|3|.960|.347|.916|.333|
|4|1.751|.629|1.791|.644|

These ratios have not converged. For example the torus linear yield drops from $`3.36\cdot10^{-5}`$ to $`4.35\cdot10^{-8}`$. The large ratio at the last spacing is particularly misleading. Changing steps per cycle from $`28m^2`$ to $`44m^2`$ at $`m=2,4`$ leaves this effect intact. [mesh.py](mesh.py) and [prop.cpp](prop.cpp) provide this control and the additional size checks.

Continuous rotations forbid nonfundamental circular harmonics of a spatially isotropic infinite sheet **in a covariant periodic response to a monochromatic field**. Rotating the drive equals shifting its phase, so $`J_x+iJ_y`$ must acquire just the corresponding unit phase. This selection rule alone is insufficient for a six-cycle pulse, a finite momentum mesh, or a strip. Direct plane integration with this pulse gives third-harmonic ratios about $`3.3\cdot10^{-8},4.8\cdot10^{-8}`$. The fifth ratios are below $`3\cdot10^{-8}`$ on the last two quadratures, with appreciable relative variation at these tiny signals. A finite rectangular torus still breaks continuous rotations.

## 4. Independent continuum calculation

Use sine modes $`\sqrt{2/H_y}\sin(j\pi y/H_y)`$ for $`1\le j\le n`$. Project $`p_y^2`$ directly to its Dirichlet eigenvalues, and $`p_y`$ to


```math
(p_y)_{ij}=\frac{-4\mathrm i\,ij}{H_y(i^2-j^2)}
 \quad(i+j\ {\rm odd}),\qquad 0\ {\rm otherwise},
```


where $`i,j`$ in the fraction are mode numbers and $`\mathrm i`$ is imaginary. In particular squaring the truncated derivative would give a different kinetic operator. Keep positive $`p_x=2\pi(j+1/2)/L`$ for $`0\le j<K`$ and include their partners. Particle-hole conjugation takes the occupied projector at one sign to the unoccupied one at the other, the reference to its complement and the current vertex to its negative. Hence the full reference-subtracted current is even in this pairing. This shortcut does **not** apply to a selected occupied subset alone.

[sine.py](sine.py) diagonalizes the static Hamiltonian and propagates unitarily. Split off $`\tau_z(p_y^2+u p_y\sigma_x)+2A_y p_y`$, diagonal in spin-$`x`$ and particle labels, from the remaining four-by-four operator, dropping the common scalar $`2p_x A_x`$ from evolution only. Compose symmetric midpoint half/full/half steps with weights $`d,1-2d,d`$, $`d=(2-2^{1/3})^{-1}`$, evaluating at the midpoint of each signed substep. On the torus and in the plane [flat.py](flat.py) and [radial.py](radial.py) instead use spin rotations of each plane wave and split off pairing. Torus momenta are $`2\pi l/H_y`$ with $`|l|\le J_y`$. Plane quadrature uses inversion partners, uniform half-circle angles and radial Gauss integration on three intervals. The finest cutoff is 10 with 18 angles per half turn and 54 nodes per panel split at 1.8 and 3.5.

The principal ratios at equal fluence are as follows. $`M`$ is steps per cycle.

|$`(n,K,M)`$, width 20|third +|third −|fifth +|fifth −|
|---|---:|---:|---:|---:|
|36,40,108|.003160|.000768|.02366|.00798|
|36,40,162|.003160|.000768|.02365|.00798|
|44,48,144|.002918|.000703|.00676|.00093|
|56,56,180|.002805|.000673|.00558|.00084|
|64,56,216|.002774|.000665|.00538|.00083|
|72,56,256|.002757|.000660|.00529|.00082|

The fifth is much more sensitive to the transverse cutoff. For the last two rows the relative changes in the four ratios are below 2%. I would use only about two significant figures for this comparison. For $`L=72,K=80`$ with $`n=56,M=180`$, the third ratios are .00281 and .00067 and the fifth .00576 and .00084. The $`y`$-linear yields at the standard length for $`n=56`$ are $`1.02\cdot10^{-7},4.11\cdot10^{-12}`$, also well above the equal-fluence circular yields. At **equal peak electric field**, using $`p=.983871`$ and $`(56,56,180)`$, the ratios to $`x`$-linear are .0143, .00365, .260 and .0193 in the column order above. This is a single-cutoff control, with no precision claim for its fifth harmonic.

## 5. What is due to the edge?

Reflection in $`y`$ through the midline, accompanied by spin rotation about $`y`$ through $`\pi`$, sends $`(B,A_x,A_y)`$ to $`(-B,A_x,-A_y)`$. It changes the sign of $`J_y`$ only. It also exchanges the two walls, reversing the chirality assigned to the lower one. Thus the signed difference $`D_h=Y_h^+-Y_h^-`$ is odd in $`B`$. [more.py](more.py) tests the interchange directly. This symmetry also holds on the torus, so by itself it cannot attribute a signal to the edge.

Use the **change on opening the transverse boundary at fixed area**. Denote the Fourier currents by $`j_s`$ on the strip and $`j_t`$ on the torus and apply $`D_h`$ as a quadratic functional of the two helicity responses. With $`\delta j=j_s-j_t`$ the wall effect is $`D_h(j_s)-D_h(j_t)`$, including both $`D_h(\delta j)`$ and the interference term. At width 20 use the last strip row and the torus with $`(K,J_y,M)=(64,27,240)`$. At width 28 use $`(n,K,M)=(68,48,168)`$ and $`(56,32,192)`$ on the corresponding torus.

|width, harmonic|strip difference|torus difference|wall effect|difference-current term|interference|
|---|---:|---:|---:|---:|---:|
|20, 3|1.911e−10|1.768e−11|1.735e−10|2.571e−10|−8.364e−11|
|20, 5|2.673e−14|2.243e−16|2.651e−14|2.737e−14|−8.589e−16|
|28, 3|1.016e−10|4.544e−13|1.012e−10|9.986e−11|1.319e−12|
|28, 5|7.660e−15|1.253e−16|7.535e−15|7.626e−15|−9.076e−17|

Thus at width 20 roughly **91% and 99%** of the differences are the wall effect by this subtraction. The magnitude of the effect is smaller at 28. Width 28 is a sensitivity check with less ultraviolet resolution. The torus difference at width 20 is already $`1.768\cdot10^{-11}`$ and $`2.244\cdot10^{-16}`$ at $`(56,23,192)`$. These are absolute contrasts in the same current units, not differences between separately normalized ratios.

Separately [paired.py](paired.py) sums the current of the occupied initial states $`-.195<E<0`$ at **both** momentum signs. It uses the corresponding positive-energy columns at positive momentum to compute the negative momentum part by particle-hole conjugation. There are twelve such occupied states at the standard length. Delete their complex amplitude from the full response before squaring, retaining the original reference. For width 20 and $`n=72`$, the resulting differences are $`2.082\cdot10^{-10},2.907\cdot10^{-14}`$. The effects of including the selected columns are therefore **negative**, about $`-1.71\cdot10^{-11},-2.34\cdot10^{-15}`$, even though their separate contrasts are positive. At $`n=56`$ changing the cutoff from .195 to .14 gives six states, and changes the fifth effect from $`-1.42\cdot10^{-15}`$ to $`+4.77\cdot10^{-15}`$. It is not a protected contribution.

This last test is a current decomposition in the fixed Hamiltonian. It neither defines an independent radiation source nor switches off dynamical coupling to the edge. The opening subtraction includes boundary modification of extended states, changes of transverse quantization and interference. It is an operational edge effect and cannot be interpreted as a percentage radiated by Majoranas. Neither the choice of drive nor the sign calibration is universal. The convergence tests are numerical, especially for the weak fifth harmonic.

## Normal-state and trivial superconducting controls

Keep the equal-fluence pulse and width 20, with $L=48$, $K=48$ positive longitudinal modes, 144 steps per cycle, 44 strip sine modes and torus $J_y=22$. Change the gap and Zeeman field in both the initial negative-energy projector and the time propagator. Use [control.py](control.py) with the supplied sine and flat modules and one BLAS thread. [Raw output](control.txt) includes the individual yields and the strip-minus-torus contrast.

|B|gap|harmonic|strip plus/minus|strip difference|torus difference|
|--:|--:|--:|--:|--:|--:|
|.55|0|3|3.76|2.613e−10|4.36e−13|
|.55|0|5|6.75|6.106e−14|1.09e−19|
|.55|.25|3|4.15|2.023e−10|1.77e−11|
|.55|.25|5|7.25|3.485e−14|2.25e−16|
|.10|0|3|1.58|1.981e−11|6.38e−13|
|.10|0|5|1.89|1.448e−14|3.48e−21|
|.10|.25|3|1.30|7.524e−12|2.05e−12|
|.10|.25|5|1.51|1.557e−15|4.31e−17|

The positive ordering is present in all four models. In particular the normal high-field case has a larger absolute difference at both harmonics and its third-harmonic contrast again comes almost entirely from the wall subtraction. At B = .10 with a finite gap the bulk is topologically trivial by the closing condition above. The observable is odd under Zeeman reversal, which also reverses the chiral branch when it exists. Neither its sign nor wall sensitivity alone identifies Majorana propagation. The controls are matched finite-cutoff comparisons. The small fifth-harmonic signals and near-zero torus differences should not be given high relative precision.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
