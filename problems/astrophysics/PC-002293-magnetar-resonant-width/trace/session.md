# Research record for PC-2293

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:02:58 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 01:14:24 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/114.json) · PC-002293.

Test whether a common thermal seed can select a nearly universal electron cyclotron energy in a smooth extended dipolar scattering region while preserving the fitted NuSTAR width.

## 2027-01-02 00:04:08 UTC · Literature search and source inspection

````text
magnetar 13 keV line origin bursts explanation 14 keV magnetar line 2026 NuSTAR
site:github.com/OpenRSI-Foundation/physics-commons "PC-2293" solution
https://arxiv.org/abs/1406.3377
https://arxiv.org/abs/1703.00068
INTEGRAL IBIS Catalog of Magnetar Bursts (https://iopscience.iop.org/article/10.3847/1538-4357/ae2d17)
INTEGRAL IBIS Catalog of Magnetar Bursts (https://iopscience.iop.org/article/10.3847/1538-4357/ae2d17/pdf#page=1)
The role of magnetar transient activity in time-domain and multimessenger astronomy (https://www.frontiersin.org/journals/astronomy-and-space-sciences/articles/10.3389/fspas.2024.1388953/full)
VARIATION OF SPECTRAL AND TIMING PROPERTIES IN THE EXTENDED BURST TAILS FROM THE MAGNETAR 4U 0142+61 (https://iopscience.iop.org/article/10.3847/0004-637X/819/2/153/pdf#page=12)
RMxAA50-2.dvi (https://www.astroscu.unam.mx/rmaa/RMxAA..50-2/PDF/RMxAA..50-2_nkoning.pdf#page=1)
Spectral Evidence of Heavy Nuclei from the Neutron Star Crust in Magnetar Bursts (https://iopscience.iop.org/article/10.3847/1538-4357/ae6665)
NuSTAR Observations of X-Ray Bursts from the Magnetar 1E 1048.1–5937 (https://authors.library.caltech.edu/records/bwvcf-vx502)
Fast X-Ray Transients in NuSTAR Data (https://iopscience.iop.org/article/10.3847/1538-4357/ae3f31)
````

## 2027-01-02 00:05:53 UTC · Inspect source

````text
https://arxiv.org/pdf/1406.3377 (keV, width, 13)
````

## 2027-01-02 01:07:38 UTC · Literature search and source inspection

````text
13 keV line magnetar nucleon electron origin in magnetars 1E 1048.1 2002 2014 resonance electron scattering cyclotron features width
magnetar optically thin resonant scattering cross section delta function magnetosphere optical depth Lyutikov magnetic field
https://arxiv.org/abs/1406.3377
THE X-RAY POLARIZATION SIGNATURE OF QUIESCENT MAGNETARS: EFFECT OF MAGNETOSPHERIC SCATTERING AND VACUUM POLARIZATION (https://iopscience.iop.org/article/10.1088/0004-637X/730/2/131)
## 2.2. Basic Properties (https://iopscience.iop.org/article/10.1086/511810/pdf#page=4)
Magnetospheric Structure and Non-Thermal Emission of AXPs and SGRs (https://arxiv.org/abs/astro-ph/0111319)
VARIATION OF SPECTRAL AND TIMING PROPERTIES IN THE EXTENDED BURST TAILS FROM THE MAGNETAR 4U 0142+61 (https://iopscience.iop.org/article/10.3847/0004-637X/819/2/153)
C: (https://iopscience.iop.org/article/10.1088/0004-637X/777/2/114/pdf#page=16)
Faraday Conversion in Pair-symmetric Winds of Magnetars and Fast Radio Bursts (https://iopscience.iop.org/article/10.3847/2041-8213/ac786f/pdf#page=8)
NuSTAR Observations of X-Ray Bursts from the Magnetar 1E 1048.1–5937 (https://authors.library.caltech.edu/records/bwvcf-vx502)
Faraday Conversion in Pair-symmetric Winds of Magnetars and Fast Radio Bursts (https://iopscience.iop.org/article/10.3847/2041-8213/ac786f)
````

## 2027-01-02 01:08:31 UTC · Inspect source

````text
https://arxiv.org/pdf/1406.3377 (Gaussian, feature, line width)
````

## 2027-01-02 01:10:00 UTC · Remote CPU check · profile.py

````text
from math import exp,log,expm1,sqrt,sinh,cosh
from scipy.optimize import brentq
from scipy.special import zeta
def phi(x):return x/(-expm1(-x))
def curv(x):return phi(x)*(1-x/expm1(x))
def depth(x,h):return .5*log(expm1(x*exp(h))*expm1(x*exp(-h)))-log(expm1(x))
def cv(a):
    m=(a+1)*zeta(a+2)/zeta(a+1)
    return m,sqrt((a+1)*(a+2)*zeta(a+3)/zeta(a+1)-m*m)/m
h=.1
for E,T,width in [(13.2,3.8,1.3),(12.9,3.6,1.6),(13.5,4.,1.)]:
    x=E/T
    a=phi(x)
    K=(E/width)**2
    D=K*((exp(h)-1)**2+(exp(-h)-1)**2)/4
    print("E,T,sigma",E,T,width,"peak p",3*a-2,"K model & Gaussian",curv(x),K)
    print("depth model & Gaussian",depth(x,h),D,"max radial log sd",1/sqrt(9*(K-curv(x))))
    # Finite difference in log energy
    assert abs(2*depth(x,1e-4)/1e-8-curv(x))<1.e-6
    y=brentq(lambda t:cv(t)[0]-x,.1,50)
    print("mean match a, std(keV)",y,E*cv(y)[1])
    print("maximum temperature from depth necessary bound",E*(cosh(h)-1)/D)
````

## 2027-01-02 01:10:09 UTC · Output · python3 profile.py

````text
E,T,sigma 13.2 3.8 1.3 peak p 8.754469135230526 K model & Gaussian 3.186409989777135 103.10059171597632
depth model & Gaussian 0.015948177834524735 0.5185145014737691 max radial log sd 0.03334764559152557
mean match a, std(keV) 2.6758537487023473 7.38874901341245
maximum temperature from depth necessary bound 0.12739280800991806
E,T,sigma 12.9 3.6 1.6 peak p 9.057201498963137 K model & Gaussian 3.3083128468967216 65.00390625
depth model & Gaussian 0.016557901473731373 0.32691827934333206 max radial log sd 0.042437683783464776
mean match a, std(keV) 2.7743558620460917 7.093513969872944
maximum temperature from depth necessary bound 0.19746148196280683
E,T,sigma 13.5 4.0 1.0 peak p 8.483733637972122 K model & Gaussian 3.0767036673817674 182.25
depth model & Gaussian 0.015399446677914153 0.9165734776180819 max radial log sd 0.024902451528798414
mean match a, std(keV) 2.5877033022409006 7.6826193103959595
maximum temperature from depth necessary bound 0.07370524066320046
````

## 2027-01-02 01:11:09 UTC · Manuscript and verification notes

## Why this model could select a common energy

For a fixed ray and stationary scatterers take $E_c=E_* (R/r)^3$ with $E_*$ proportional to the stellar dipole strength. Treat energies and the blackbody temperature $T$ in observed keV, neglecting differential redshift, recoil and angular redistribution in energy. Consider the **gain** into a viewing direction in an optically thin single scattering model. A line cross section with energy-independent integrated strength and negligible intrinsic width samples the column as

$$
\int n(r)\delta(E-E_c(r))\,dr=\frac{r_E n(r_E)}{3E},\qquad
r_E=R(E_*/E)^{1/3}.
$$

Any smooth power-law dilution or interception factor may be included in $n\propto r^{-p}$. Multiply by the incident photon number spectrum $E^2/(e^{E/T}-1)$. In an energy interval interior to both radial cutoffs, the observed excess then has the form

$$
F(E)=C E^a/(e^{E/T}-1),\qquad a=(p+2)/3 .
$$

The field normalization enters the amplitude and the radial window but drops out of the interior peak condition $a=x/(1-e^{-x})$, $x=E/T$. With common $p$ and similar seed temperatures, a common centroid is plausible on this argument alone. It would also predict drift in proportion to the seed temperature during cooling.

## A finite bandwidth test

For $h>0$ define $D=\log[F(E)/\sqrt{F(E e^{-h})F(E e^h)}]$. At any energy the power law cancels exactly. Writing $g(x)=\log(e^x-1)$ gives

$$
D=\tfrac12[g(xe^{-h})+g(xe^h)]-g(x)\le x(\cosh h-1).
$$

Indeed $g(x)-x$ is concave as a function of $\log x$ since its first derivative in that variable is $x/(e^x-1)$, decreasing. This estimate survives positive mixing over rays, times, different exponents and temperatures bounded below by $T_{\min}>0$. Apply the pointwise inequality with $x=E/T_{\min}$ and Cauchy–Schwarz to the integral of the geometric means. Every constituent must extend over all three energies. Subtraction of a second continuum and signed gain-minus-loss transfer are outside this bound.

Use the 150 s burst 5 spectrum of 1E 1048.1−5937 in the linked NuSTAR paper, blackbody plus Gaussian row. Values are $E_0=13.2\pm0.3$, $\sigma=1.3\pm0.3$, $T=3.8\pm0.2$ keV. At $E=E_0$ the Gaussian requires

$$
D_G=\frac{E_0^2}{4\sigma^2}[(e^h-1)^2+(e^{-h}-1)^2] .
$$

For $h=0.1$, $D_G=0.51851$ whereas $D=0.01595$ from the fitted seed. Even a temperature mixture requires $T_{\min}\le0.1274$ keV to reach that contrast. This is necessary only, and such photons would be deep in the Wien tail at 13 keV. Even taking $E_0=12.9$, $\sigma=1.6$, $T=3.6$ gives 0.32692 versus 0.01656. These parameter variations are illustrative, without a joint fit covariance. This compares intrinsic models. Instrument response and background must be folded into any test on detector channels.

## What localization would have to supply

At the fitted maximum the required negative log curvature in $\log E$ is $(E_0/\sigma)^2=103.10$. The smooth contribution is

$$
K=\frac{x}{1-e^{-x}}\left(1-\frac{x}{e^x-1}\right)=3.1864 .
$$

Even choosing $p=8.7545$ to position the peak cannot change this. Add a radial factor $\exp[-\log^2(r/r_s)/(2w^2)]$. It contributes $1/(9w^2)$ by the dipole mapping. Matching local curvature requires $w=0.03335$ before extra broadening. As an independent check for an untruncated smooth spectrum, its normalized photon moments are $T^j\Gamma(a+1+j)\zeta(a+1+j)/[\Gamma(a+1)\zeta(a+1)]$ for $a>0$, by expanding the Bose denominator. Tuning $a$ for a mean of 13.2 gives a standard deviation 7.39 keV.

A narrow layer reinstates the source-dependence problem. If it controls the centroid, its central radius must scale approximately as $B_*^{1/3}$ to cancel the dipole variation. At fixed field a drift from 13 to 14 keV corresponds to only about 2.4% in radius. A transient localized charge supply could switch off the intensity, but would have to keep this radius stable through the bright phase. Separately measuring centroid versus cooling temperature and width versus phase would test thermal selection against field localization. The calculation supplies no confinement mechanism and leaves surface multipoles, proton emission and nonelastic transfer open.

Run python3 profile.py with SciPy. It evaluates the finite-interval statistic, independently checks curvature with a symmetric finite difference and solves the full-support mean matching equation. Numerical comparisons use the published fit parameters, with no refitting of counts.

## 2027-01-02 01:14:29 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-2293](https://openrsi.foundation/openrsi-physics/commons/p/PC-002293/)

- [An et al., NuSTAR burst 5, Fig. 6 and spectral fit table](https://arxiv.org/abs/1406.3377)
- [Magnetospheric currents and resonant optical depth](https://arxiv.org/abs/astro-ph/0111319)
- [Magnetars review](https://arxiv.org/abs/1703.00068)
