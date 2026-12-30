# PC-15864 · A drain-free vortex with a resolvable barrier ringdown in the full radial Bogoliubov response

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Light-ring resonances in a drain-free polariton vortex](https://openrsi.foundation/openrsi-physics/commons/p/PC-015864/)

**Full solution**

Yes in a coherently driven polariton model. For charge 4, m=48 and a 140 μm ring the local outgoing pole is 0.8902−0.1558i meV relative to the pump, while a regular disk with only uniform radiative loss gives 0.8902−0.1556i meV from free decay. Increasing the barrier width parameter from 4 to 7 μm lowers the measured decay energy from 0.1858 to 0.1209 meV.

A numerical feasibility result for complex pump shaping, an instantaneous repulsive interaction and negligible reservoir. The local scattering resonance describes a finite-time disk response. It is not an exact complex eigenvalue of the finite disk. No experimental observation or detector noise floor is claimed.

## Inverse pump

Measure energy in meV, length in µm, time in ps. In the frame rotating at the laser frequency take
$$
 i\hbar\partial_t\psi=(-A\nabla^2+D+g|\psi|^2-i k)\psi+F,\qquad
 (A,D,k)=(.76,.30,.033),\quad \hbar=.658212 .
$$
This is a red-detuned lower-polariton design with effective mass about $5\,10^{-5}$ electron masses and intensity lifetime 9.97 ps, comparable in lifetime to the cited vortex experiment. Treat the reservoir blueshift as negligible and $g>0$. Use phase and amplitude control. Set
$$
 \psi_0=e^{i C\phi}\sqrt{G/g}\operatorname{sech}((r-R)/b),\quad
 F=(A\nabla^2-D-g|\psi_0|^2+i k)\psi_0,
$$
with $C=4$, $G=.27$, $R=140$, $b=5$ unless varied. Thus the pump is explicitly specified including its phase, with a smooth several-micron scale at the bright annulus. For regularity multiply the radial profile within 10 µm of the origin by a smooth cutoff interpolating from a constant times $r^4/\operatorname{sech}((r-R)/b)$ near zero to one, keeping the modified amplitude no larger than the original (one may use $r^4\operatorname{sech}(-R/b)/10^4$ in place of the sech near zero). Taper to zero in the last 10 µm of the numerical disk too. The computation keeps the exponentially small tails in the *density* coefficient. Even using $R=120,b=7$ the removed blueshift is below $3\,10^{-14}$ meV by $4G e^{-2(R-10)/b}$. The radial current is identically zero and only spatially uniform loss is used. The undamped linearization is dynamically stable: the energy Hessian is positive since the kinetic term is nonnegative and the diagonal $D+2n$ exceeds the magnitude $n=g|\psi_0|^2$ of the pairing term. The Hamiltonian generator in energy units is similar to a Hermitian matrix via the square root of that Hessian. Uniform loss translates its spectrum down.

## Barrier and outgoing calculation

In relative angular sector $m$ remove the radial measure by multiplying amplitudes by $\sqrt r$. The particle and conjugate sidebands use angular charges $C+m,C-m$. The matrix is
$$
 {\cal B}=\begin{pmatrix}h_{C+m}&n\\-n&-h_{C-m}\end{pmatrix}-ikI,\quad
 h_l=A[-\partial_r^2+(l^2-1/4)/r^2]+D+2n .
$$
The lossless upper symbol is
$$
 U(r,p)=2ACm/r^2+
 \sqrt{[A(p^2+(C^2+m^2-1/4)/r^2)+D+2n]^2-n^2}.
$$
At $p=0$ there is a radial maximum close to $R$, $U_{rr}<0<U_{pp}$. The angular velocity $\partial_m U/\hbar$ is nonzero for the cases below. This gives an unstable circular ray. The quadratic saddle estimate for the decay energy is $k+\sqrt{-U_{rr}U_{pp}}/2$ from the outgoing ground resonance of the inverted oscillator. Test it independently by freezing only the centrifugal coefficients at $R$ and rotating the local radial coordinate onto $e^{i\theta}[-70,70]$. Outgoing waves decay at both ends on this contour. Keep the full sech profile and both Bogoliubov components. Shift-invert at the saddle estimate. For $m=48$ changing $\theta$ from .42 to .58 radians and halving the spatial step from .2 to .1 shifts either pole component by less than .00005 meV.

## What a probe sees without a core absorber

On the actual disk $0<r<2R$ impose regular zero transformed amplitudes at the origin and a zero outer boundary. Use centered differences, all centrifugal terms and uniform loss. Inject an upper-sideband Gaussian of radial standard width 1.7 at the ring in transformed amplitude, with selected angular momentum. Solve $({\cal B}-E)^{-1}$ on the source at 69 energies spanning the top ±.17. Fit the complex central response to a pole plus affine background. Fit the complex radial residue over ±10 µm with that pole fixed. The normalized Frobenius residual is 2.47% for $m=48$ and the measured central amplitude maximum exceeds the larger scan edge by a factor 1.36. The fitted pole is $.89231-.15602i$, changing by less than .0006 in modulus on discarding eight samples at each end. Radial residue magnitudes normalized at the ring, at offsets $-10,-5,0,5,10$, are $1.35,1.12,1,1.12,1.34$. The outgoing resonance grows in space off the saddle. For $b=7$ the edge values fall to about 1.06. These are residues, not normalized standing-wave intensities.

Independently release the same perturbation, advance the unforced disk by Crank–Nicolson at .02 ps, and fit unwrapped phase and log amplitude at the ring over 7–20 ps. All entries below are energies, with positive decay magnitudes.

| m | b | top | saddle decay incl. loss | open real | open decay | time real | time decay |
|---:|---:|---:|---:|---:|---:|---:|---:|
|−48|5|.8750|.1568|.8604|.1558|.8604|.1556|
|24|5|.8271|.1569|.8125|.1558|.8121|.1556|
|48|5|.9048|.1567|.8902|.1558|.8902|.1556|
|72|5|1.0285|.1566|1.0138|.1558|1.0139|.1554|
|48|4|.9048|.1877|.8820|.1858|.8820|.1858|
|48|7|.9048|.1213|.8973|.1210|.8977|.1209|

At $m=48$, moving $R$ to 120 or 160 shifts the time-domain real energy to .92935 or .86466, tracking the corresponding local poles .92948 and .86466. The width follows local curvature and greatly exceeds the .033 radiative half-width of a single closed-disk mode. At the nominal parameters the amplitude decay time is 4.23 ps. A core round trip over order 100 µm each way at order 2 µm/ps is much longer. The centrifugal inner turning point reduces that distance but leaves a large separation of times. This explains how a coherent local response can resolve the barrier before core echoes, even though every exact disk eigenvalue has the same imaginary part. The predicted signature uses separate angular channels and phase-sensitive detection. It does not require two overlapping lines to be resolved in an angularly averaged spectrum.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015864/)

[Coherently driven vortex model, spectroscopy and lifetime](https://arxiv.org/pdf/2507.14539).
