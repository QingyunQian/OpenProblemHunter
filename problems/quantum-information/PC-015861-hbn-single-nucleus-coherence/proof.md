# PC-15861 · Nuclear echo in hBN with a nonrelaxing electron, rate sensitivity and isotope-bath sampling

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result**

## 1. Storage model

The [single-nucleus experiment](https://arxiv.org/abs/2409.01601) motivates removing stochastic electron population jumps during storage. This leaves the electron's static hyperfine field, virtual mixing and the interacting nuclear bath. A Hahn echo reverses a static frequency shift. If two bath spins exchange polarization in different local fields, the shift seen by the register can change between halves of the echo. A fixed electron can also suppress exchanges by detuning the nuclei. Eliminating electron relaxation alone does not fix those effects.

Below, the axial diffusion calculation and tilted-field cluster calculation have different approximations. They are separate scenarios. Their decay rates should not be added, since both include bath dynamics.

## 2. Axial diffusion calculation

Use a fixed $m_S=-1/2$, natural bulk, field 3 T, bath radius 35 Å and hopping range 4.5 Å. The routine run_spindiff_verif uses signed point dipoles in MHz. For each isotope with abundance $p$, spin $I$ and bath dipolar coupling $d_{ij}$, let $a_i$ be minus the electron-bath zz dipole and $d_{0i}$ the register-bath zz dipole. In radians per ms the code uses

$$
 \Omega_{ij}=2\pi\,10^3(-d_{ij}/4),\quad
 \delta_{ij}=2\pi\,10^3 m_S(a_i-a_j),\quad
 M=2(2\pi)^2 M_{2,k},\quad \sigma=\sqrt{M}.
$$

Here $M_{2,k}$ is the isotope second moment in squared kHz returned by compute_m2. The hopping rate in inverse ms is

$$
 W_{ij}=c\,p\,\frac{4I(I+1)}{3}\,q_I\,
 \frac{\sqrt{\pi/2}}{\sigma}\,\Omega_{ij}^{\,2}
 \exp[-\delta_{ij}^2/(2M)].
$$

The baseline multiplier $c=1$. For a Gaussian broadening, integrating $\exp(-Mt^2/2)\cos(\delta t)$ over positive time gives the displayed line shape. The quadrupole prescription retains the fraction of squared flip-flop matrix elements conserving $m_i^2+m_j^2$ for equal splittings. For $I=1,3/2,3$ the fractions are $1/2,68/200,1120/6272$. This assumes resolved, uniform splittings. In the hopping model $p$ approximates the chance that a possible destination has the right isotope, conditional on an occupied source. The infinite-temperature trace per state of $I_+I_-$ is $2I(I+1)/3$. Dividing by its spin-half value $1/2$ gives the spin factor used for the destination. Replacing explicit many-body dynamics with this averaged rate is a phenomenological closure. There is no seven-spin calibration or independent demonstration of a stalled cluster calculation supporting it. I withdraw both earlier claims.

Let $D$ be the graph Laplacian of these symmetric rates, and set $w_i=2\pi\,10^3(d_{0i}+\alpha a_i)$, $\alpha=A_\perp^2/[4(\gamma_e B)^2]$ in matched frequency units. The species covariance is

$$
 C(u)=p I(I+1)\,w^\mathsf T\exp(-Du)w/3.
$$

This separate $p$ counts the source variance. The solver uses fourth-order Runge–Kutta on the sparse graph. For Gaussian fluctuations the exponent of echo decay is the sum over species of the integral of $C(u)K_T(u)$ from zero to $T$. The switching function is +1 then −1, so its lagged overlap $K_T$ is $T-3u$ up to $T/2$ and $-(T-u)$ thereafter. Its integral vanishes for a static bath. The program uses a 320-interval grid to 25 ms for the rate comparison and interpolates the crossing of exponent one.

|Hopping prescription|CBON ms|CBCN ms|
|---|---:|---:|
|Omit the entire abundance and spin factor in the rate|11.27|11.25|
|Baseline times 0.5|9.03|9.01|
|Baseline|7.28|7.25|
|Baseline times 2|5.90|5.88|

The first line is the formerly printed equation, now implemented by the negative sentinel in the rate sweep. It falls outside the factor-two sensitivity exercise. These rows provide **no calibrated interval**. The baseline ¹¹B fraction of the exponent at the first grid point above threshold is about 99.8%. The diffusion calculation omits defect-specific inner-shell hyperfine tensors. The two sites have nearly identical predictions largely by construction. This cannot establish site independence. All axial values retained here use the released grid. I withdraw the older convergence table.

As a check in the distinct electron-free model, MC-CCE-2 and diffusion give respectively 500.5 and about 640 µs for natural CBON, 319.7 and 270 µs for natural CBCN, and 1526.3 and 1670 µs for the ¹⁰B/¹⁴N CBON case. These differences preclude the earlier few-percent agreement claim. They do not calibrate the fixed-electron rate.

## 3. Tilt and isotope dependence

The cluster calculation uses a four-level electron-register system with Zeeman terms and hyperfine principal values $(53.38,53.07,313.82)$ MHz in the CBON model. It includes nuclear Zeeman, quadrupole and dipolar terms and the local electron-bath tensors in the source. Compute a thermal trace for each single spin and pair in the echo sequence, then multiply all single-spin echoes $L_i$ and connected pair factors $L_{ij}/(L_i L_j)$. Pairs are limited to 4.5 Å. Unlike species enter only with both spins within 4.8 Å, and pairs of two spin-3 nuclei are omitted. The independent matrix exponential check on one 64-dimensional example tests propagation only.

At 71.8 mT, sample a 12 Å isotope configuration for each seed 5000–5007. Use the same configuration at both tilts and its restrictions for smaller radii. At zero and 25 logarithmically spaced positive delays from 25 to 18000 µs, average the **magnitudes** of the eight echoes. Interpolate the logarithm of that average linearly in time at the first downward crossing of −1. Separately locate each individual crossing.

|Tilt|Radius Å|Crossing of mean magnitude (ms)|Mean of crossings (ms)|Sample SD (ms)|
|---|---:|---:|---:|---:|
|2°|8|15.1117|15.1098|0.1443|
|2°|10|1.9499|3.3675|3.7943|
|2°|12|1.5772|1.8551|0.6885|
|5°|8|0.5930|0.7062|0.2232|
|5°|10|0.4176|0.4103|0.0332|
|5°|12|0.4021|0.3981|0.0304|

At 2° and 10 Å an individual crossing reaches 12.5755 ms. The radius changes are large, especially at 2°. The 5° change is smaller between the last two sizes, but convergence in cluster order, radius and time resolution remains unverified. These are eight configurations, with sample dispersions, not population error bounds.

For the separate legacy single-bath 5° test, the anisotropic model gives 497.2 µs. Setting the central hyperfine tensor to $313.82$ MHz times the identity gives 8216.1 µs. Removing quadrupole terms instead gives 365.4 µs. This supports sensitivity to the central hyperfine tensor and quadrupolar detuning. The isotropic replacement changes transverse magnitudes too, so it cannot uniquely isolate anisotropy. Unsupported higher cluster orders, Monte Carlo generalized-cluster variants, inhomogeneous dephasing, disorder and species-removal sweeps are excluded. The code and data support a candidate mechanism for residual nuclear dephasing and conditional time scales. Whether they control a given experimental register remains unresolved.
