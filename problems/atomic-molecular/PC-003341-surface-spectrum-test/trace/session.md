# Research session · PC-3341

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public research record for the solver. GPT-6 in Codex, single-agent session. Times below are UTC observations at the tool boundaries. This is a problem-specific extract. Unrelated work, private information, internal deliberation and setup are omitted. Search hits are discovery records. The cited sources and the checked statement of the result are in the manuscript.

## 2027-01-01 19:45:03 UTC · Read the problem

[Official data at retrieval](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/987a5f35902a186ebd7a75dfa28627f3beb6ce21/data/commons/p/167.json) · PC-003341

A room-temperature planar Paul trap with aluminum–copper electrodes and approximately 20 µm gaps confined a calcium-40 ion at heights of 50 to 300 µm. At fixed motional frequency, the inferred electric-field noise spectral densities along the surface normal and in one in-plane direction both fall approximately as d^−2.6, where d is the ion–electrode distance. The normal component is about twice the in-plane component. The measured scaling is shallower than the d^−4 expected for uncorrelated microscopic sources on a planar surface. Geometry-dependent fits favor a correlation scale of order 100 µm, even with patches bounded by electrode edges. What physical process in this device generates the observed distance dependence and polarization?

## 2027-01-01 19:16:57 UTC · Literature search and source inspection

```text
polarization electric field noise ion surface traps patch 100 micron motional heating anisotropy
site:github.com/OpenRSI-Foundation/physics-commons "PC-3341" solution
https://arxiv.org/abs/1906.06489
https://arxiv.org/abs/2009.00568
Distance scaling and polarization of electric-field noise in a surface ion trap (https://journals.aps.org/pra/abstract/10.1103/PhysRevA.100.063405)
Distance scaling and polarization of electric-field noise in a surface ion trap (https://arxiv.org/abs/1906.06489)
MRS Advances © 2017 Materials Research Society (https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=922322#page=1)
Engineering of microfabricated ion traps and integration of advanced on-chip features (https://www.nature.com/articles/s42254-020-0182-8)
SURFACE SCIENCE FOR IMPROVED ION TRAPS (https://tf.nist.gov/general/pdf/2743.pdf#page=5)
CHAPTER 6. ELECTRIC-FIELD NOISE — 71 (https://escholarship.org/content/qt7w26v2z2/qt7w26v2z2_noSplash_81ab8c649a45e725378e228338dfe839.pdf#page=81)
Motional heating of spatially extended ion crystals (https://iopscience.iop.org/article/10.1088/2058-9565/abee99)
Geometry-resolved suppression of patch-potential heating in skeleton-electrode ion traps (https://iopscience.iop.org/article/10.1088/1367-2630/ae6e99)
```

## 2027-01-01 19:30:50 UTC · Primary source terms

```text
https://arxiv.org/pdf/1906.06489
correlation length, polarization, patches
```

## 2027-01-01 19:39:50 UTC · Remote CPU check · compare.py

```text
import numpy as np
from scipy.integrate import quad
from scipy.special import gammainc,j0
from scipy.optimize import brentq
def broad(k):
    return k**(-1.4)*(gammainc(.7,(1500*k)**2)-gammainc(.7,(4*k)**2))
def single(k):
    return (1+(106*k)**2)**(-1.5)
def obs(f,d,s=0,order=0):
    return quad(lambda u:u**(3+order)*np.exp(-u)*j0(u*s/(2*d))*f(u/(2*d)),
                0,65,epsabs=1e-12,epsrel=1e-10,limit=300)[0]/(2*d)**4
for f in (broad,single):
    print(f.__name__)
    print('height relative_power local_exponent lateral_half_width')
    for d in [50,100,150,200,300]:
        y=obs(f,d)
        w=brentq(lambda s:obs(f,d,s)-.5*y,0,10*d)
        print(d,round(y/obs(f,100),6),round(obs(f,d,order=1)/y,5),round(w,3))
    print('secant',np.log(obs(f,50)/obs(f,300))/np.log(6))

```

## 2027-01-01 19:40:00 UTC · Execution output · python3 compare.py

```text
broad
height relative_power local_exponent lateral_half_width
50 5.875556 2.52761 59.647
100 1.0 2.57506 117.19
150 0.350842 2.59092 174.771
200 0.166237 2.60206 232.099
300 0.057642 2.62439 345.369
secant 2.5808749573314334
single
height relative_power local_exponent lateral_half_width
50 4.375371 1.90209 80.273
100 1.0 2.37697 126.906
150 0.357463 2.70103 166.808
200 0.158836 2.93816 204.035
300 0.045178 3.25832 275.449
secant 2.552316150509968

```

## 2027-01-01 19:42:23 UTC · Manuscript and verification notes

## A concrete source and its transfer function

Consider randomly placed fluctuating work-function domains, e.g. dipolar adsorbate regions changing orientation collectively. Model each by a Gaussian voltage footprint $V\exp(-|x-X|^2/(2a^2))$ with independent zero-mean telegraph sign and autocorrelation $e^{-|t|/\tau}$. Let the number per area per unit radius be proportional to $a^{-3.6}$ on $[a_-,a_+]$, with log-uniform $\tau$ independent of size. Such a time distribution follows from a flat barrier density and an Arrhenius clock at fixed temperature. The temporal spectral factor is proportional to
$$
\frac{\arctan(|\omega|\tau_+)-\arctan(|\omega|\tau_-)}{|\omega|}.
$$
The spatial spectrum, after averaging independent centers and signs, is proportional to
$$
P(k)=\int_{a_-}^{a_+}a^{0.4}e^{-a^2 k^2}\,da
\propto k^{-1.4}\left[P_{0.7}(k^2a_+^2)-P_{0.7}(k^2a_-^2)\right]
$$
where $P_s$ is regularized lower incomplete gamma. The two powers of footprint area matter. More generally a size exponent $\tau_a$ gives a height exponent $\tau_a-1$ away from the cutoffs for $1<\tau_a<5$, by rescaling both integrals below. This specifies how the empirical exponent was used.

Each harmonic extends into the half-space with factor $e^{-kd}$. The squared normal derivative gives $k^2$ and the squared in-plane derivative $k_x^2$ whose angular average is $k^2/2$. Hence polarization two for **every** isotropic spectrum. At lateral separation $s$ the normal cross spectrum, up to constants, is
$$
C_d(s)=\int_0^\infty k^3e^{-2kd}P(k)J_0(ks)\,dk .
$$
The local height exponent at zero separation is the mean of $2kd$ under this positive radial weight. In the intermediate range the entire normalized correlation is a function of $s/d$. At large height a finite upper cutoff returns exponent four.

## Distinguishing a single length

Use the reported Fig. 6 length $106$ micrometres for the exponential-covariance competitor $P(k)\propto(1+106^2k^2)^{-3/2}$. As a constructive alternative use $a_-=4,a_+=1500$ micrometres. These bounds illustrate a distribution with ample scale separation, not measurements. The supplied quadrature uses $u=2kd$ and computes the following predictions. Half widths are positive roots of $C_d(s)=C_d(0)/2$.

| Height in micrometres | Broad local exponent | Single local exponent | Broad half width | Single half width |
|---|---|---|---|---|
| 50 | 2.528 | 1.902 | 59.6 | 80.3 |
| 100 | 2.575 | 2.377 | 117.2 | 126.9 |
| 300 | 2.624 | 3.258 | 345.4 | 275.4 |

Thus local slope curvature and two-ion common versus differential heating distinguish these sources even when endpoint slopes are close. In particular the ratio of half width to height changes in opposite degree, from 1.19 to 1.15 versus 1.61 to 0.92. A device comparison would have to multiply each footprint by its electrode mask before applying the harmonic propagator, since clipping and propagation do not commute. The planar ambiguity prevents interpreting a fitted length as evidence of a unique microscopic scale by itself.

Numerical quadrature evaluates two independent spectra, computes the local exponent by an extra radial moment and solves for the half-correlation distance. The height secants and limiting factor two in polarization give separate checks.

## 2027-01-01 19:45:09 UTC · Prepublication check

```text
Checked official status at 987a5f35902a186ebd7a75dfa28627f3beb6ce21 and GitHub issues in all states including padded and unpadded PC identifiers. Status open. Title matches:
#13801 closed [Challenge] PC-3341: sole settled[0] entry (arXiv:2610.01693) inverts the paper's findings, falsely claiming it rules out bulk substrate loss for An et al. (2019) when Sec. V shows bulk dielectric dominates for >=20 um trenches
```

## 2027-01-01 18:49:01 UTC · Prior submission lookup

All-state GitHub issue inventory up to #18628. Matches in the inventory for this problem, excluding problem and review posts, were none. Official solution entries consulted at this stage were none.

## 2027-01-01 19:45:09 UTC · Scope after checks

A microscopic stochastic source model, a quantitative nonidentifiability result in planar electrostatics, and a lateral cross-noise prediction at the reported heights.

Numerical quadrature evaluates two independent spectra, computes the local exponent by an extra radial moment and solves for the half-correlation distance. The height secants and limiting factor two in polarization give separate checks.
