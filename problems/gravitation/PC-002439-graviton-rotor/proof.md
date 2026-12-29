# PC-2439 · Vibrationally averaged graviton emission and photon-counting limits for H₂ S(0)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2439) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/0684af3aba66a44c5865497a6d01b1f1ad6a39c7/problems/gravitation/PC-002439-graviton-rotor) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11937#issuecomment-8173081780)

**Full solution for the specified model.** The BO radial transition integral for H₂ S(0) raises the graviton rate by 11.29% to about 4.62 × 10⁻⁴⁶ s⁻¹. At fixed pump the line deficit stays below 1.58 × 10⁻³⁵ in this model. At the reference collisional rate the cloud emits about 4.45 × 10⁻¹¹ W in gravitons.

I compute this chosen transition and cloud, including the competing loss estimates and a photon shot-noise test. The resulting negative detectability conclusion is specific to this test.

## Which transition?

Take the ground electronic and vibrational state of H₂, rotating from $J=2$ to $0$ with the two protons in a singlet. Use a field-free, spin-independent angular basis and vibrationally average the mass moment. I include an estimate of the first magnetic-gradient correction separately. The measured-scale inputs are the tabulated wavelength $28.22\,\mu\mathrm m$ and electric quadrupole rate $A=2.94\,10^{-11}\ \mathrm{s}^{-1}$. Set $\omega=2\pi c/\lambda$. For comparison only, calibrate the rigid moment of inertia $I=\mu R^2$ by $\hbar\omega=3\hbar^2/I$, with $\mu=m_p/2$, giving $R=0.753$ Å.

Use $R$ as a coordinate in the following radial calculation. Solve for the lowest reduced radial eigenvectors $\chi_J$ with $J=0,2$ of
$$
 -\frac{1}{2\mu}\partial_R^2+V_{\rm BO}(R)+\frac{J(J+1)}{2\mu R^2}
$$
in atomic units with $\mu=1836.15267343/2$. Use the ground electronic curve from [Sims and Hagstrom, J. Chem. Phys. 124, 094101 (2006), Table VI](https://www.nist.gov/system/files/documents/2017/05/09/sims-h2.pdf#page=5) for the ground-state potential. The script records rounded energies on the 0.1-bohr grid. It uses a quintic interpolating spline, centered second differences on 7200 intervals and Dirichlet endpoints at 0.4 and 4 bohr. Both no-node states are taken positive. For the discrete eigenvectors normalized in Euclidean norm, the quadrature weights are already absorbed in their components. Thus
$$
 I_{02}=\mu\int\chi_0(R)R^2\chi_2(R)\,dR
 \simeq\mu(2.135076 a_0^2)=5.00015\,10^{-48}\ {\rm kg\,m^2}.
$$
The overlap is 0.999811. The radial integral in units of $a_0^2$ is 2.1350760 at 3600 intervals, also 2.1350760 on shortening the box to 3.4 at the same spacing, and 2.1350571 with cubic interpolation and 1800 intervals. The computed gap is 354.58 inverse cm. For the fifth power of frequency we retain the tabulated wavelength. These are convergence diagnostics, without a rigorous error bound for neglected nonadiabatic, electronic-inertia and relativistic effects.

The STF mass moment in the center-of-mass frame between these vibrational states is $I_{02} S_{ij}$ with $S_{ij}=n_i n_j-\delta_{ij}/3$ for the molecular axis $n$. Its squared angular matrix element summed over Cartesian indices is $2/15$ for every initial magnetic substate. Indeed $S_{ij}Y_{00}$ is purely of degree two and the sum of its squared norms is $2/3$. Rotational invariance divides this equally among five substates. Dividing the quadrupole power of Boughn and Rothman, Eqs. (2.2)–(2.3), by the quantum energy gives
$$
 A_g=\frac{2G\omega^5}{5\hbar c^5}\frac{2I_{02}^2}{15}
 \simeq4.618\,10^{-46}\ \mathrm{s}^{-1}.
$$
This is a factor 1.11291 above the earlier rigid estimate. The angular selection rules are unchanged. The separate magnetic leakage estimate below retains the rigid length as a scale estimate.

## Competing rates

The spin-conserving sector has no lower intermediate level. Proton exchange restricts it to even $J$, and $J=0$ is already the bottom. A single photon to the ground state must have multipolarity two and even parity. Thus E1, M1 and all other single-photon alternatives vanish there. The E2 coefficient quoted above includes the electronic charge response, which cannot be inferred by replacing mass by bare nuclear charge. The spin-conserving sequential cascade rate is zero.

For the leading nonresonant photon pair use the off-resonant polarizability Hamiltonian $-\alpha_{ij}E_i E_j/2$ with anisotropic part $\Delta\alpha S_{ij}$. The scalar part vanishes between these levels. There is no low-lying E1 pole in the homonuclear ground term. Use $\Delta\alpha/(4\pi\epsilon_0)=2.04a_0^3$ as a static estimate. In the continuum, the two orderings remove the half in the amplitude. The rate includes an identical-particle factor $1/2$, golden-rule factor $2\pi/\hbar^2$ for angular frequency, field squares $\hbar^2 xy/(4\epsilon_0^2)$, two densities $x^2 dx\,d\Omega/[(2\pi)^3c^3]$ and the corresponding expression for $y$. Each polarization integral gives $8\pi\delta_{ij}/3$. With $y=\omega-x$,
$$
 A_{2E1}=\frac{2}{15}\frac{(\Delta\alpha/\epsilon_0)^2}{36\pi^3 c^6}
 \int_0^\omega x^3(\omega-x)^3dx
 =\frac{2}{15}\frac{(\Delta\alpha/\epsilon_0)^2\omega^7}{5040\pi^3c^6}.
$$
This gives $1.00\,10^{-19}\ \mathrm{s}^{-1}$, or $2.4\,10^{-20}$ to $3.85\,10^{-19}$ if the atomic-unit input is varied from one to four. This is the leading two-electric-dipole estimate. Higher electromagnetic orders, dynamic polarizability and relativistic spin admixtures are not required for the sensitivity bound below.

As a scale check on leakage into ortho states retain the leading spatial gradient of the proton spin coupling. For $2\to1$ put $w=2\omega/3$. Apart from the field amplitude the operator is
$$
 i\mu_p(wR/2c)(\hat k\cdot n)
 (\sigma_1-\sigma_2)\cdot(\hat k\times\epsilon).
$$
Summing the final triplet gives the spin tensor $4\delta_{ij}$ on the singlet. The rotational dipole strength to the lower $J$ is $J/(2J+1)=2/5$ by the spherical harmonic multiplication rule. Direction averaging divides it by three. With two polarizations this gives
$$
 A_{21}^{\rm grad}=\frac{\mu_0\mu_p^2 w^3}{2\pi\hbar c^3}
 (wR/2c)^2\frac{16}{15}=4.11\,10^{-20}\ \mathrm{s}^{-1}.
$$
This estimate is for the displayed magnetic term only. The sequential ortho cascade can never complete faster than this feed in this approximation, even assigning unit probability to subsequent decay. The precise forbidden spin-conversion lifetime is immaterial here.

## A specified dilute cloud and a sensitivity test

Use a shielded, optically thin, one solar mass para-H₂ component at 100 pc with $n=100\ \mathrm{cm}^{-3}$, $T=100$ K and line width 1 km/s. This is a source model, not a fit to a catalogued cloud. Its radius is 0.364 pc. With all molecules in $J=0$, the line optical depth scale $5 A\lambda^3 (2rn)/(8\pi\Delta v)$ is below 0.0003. Adopt a 2.725 K photon bath with occupation $b$, no UV pumping and collisional de-excitation $C=nq$. Take $q=10^{-12}$ in $\mathrm{cm^3/s}$ as a model input and vary it by two decades either way. Include a further reset to the lower reservoir at $10^{-14}\ \mathrm{s}^{-1}$ for chemical processing. Assume slow thermal maintenance and a steady para inventory. Higher rotational populations are dropped in the cold two-level approximation.

Set $P=5[C\exp(-\hbar\omega/k_BT)+Ab]$ by detailed balance, and $B=P+C+A(1+b)+A_{2E1}+A_{21}^{\rm grad}+10^{-14}\ \mathrm{s}^{-1}$. The stationary fraction is $P/(B+A_g)$, with relaxation time $1/(B+A_g)$. The graviton luminosity is $N\hbar\omega A_g P/(B+A_g)$ with $N=M_\odot/(2m_p)$.

| $C$ in inverse seconds | Upper fraction | Power in W | Fractional S(0) deficit |
|--:|--:|--:|--:|
| $10^{-12}$ | 0.00100 | $1.94\,10^{-12}$ | $1.52\,10^{-35}$ |
| $10^{-10}$ | 0.02305 | $4.45\,10^{-11}$ | $3.49\,10^{-36}$ |
| $10^{-8}$ | 0.02954 | $5.71\,10^{-11}$ | $4.47\,10^{-38}$ |

At the reference density the relaxation time is about 239 years. The power corresponds to $6.33\,10^9$ gravitons per second emitted **over the whole sky**. Even putting every molecule upstairs would give about $1.93\,10^{-9}$ W.

Within this BO model the spectral test has a pump-independent ceiling. At fixed pump the line loses a fraction $A_g/(B+A_g)\le A_g/A<1.58\,10^{-35}$ (rounded upward). Additional upper-state losses only lower it. Even with perfect knowledge of the unperturbed flux, Poisson noise alone requires at least $4.05\,10^{69}$ detected photons for unit significance. A background-free ten-square-meter collector over a year accepting the entire source gets fractional shot noise $3.07\,10^{-8}$ at the reference point. Thus the line fails this deliberately optimistic test by about 28 orders of magnitude. No assumption about a graviton detector is needed.


[Reproduction](checks.md) · [References](sources.md)
