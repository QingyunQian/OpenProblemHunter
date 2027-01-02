# Research record for PC-5937

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:02:58 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:39:34 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/296.json) · PC-005937.

Separate the three proposed tests for the actual modulus observable in an explicit limiting ensemble. The transverse magnetic field is a solenoidal vector in each perpendicular plane.

## 2027-01-02 00:04:17 UTC · Literature search and source inspection

````text
KAW wave turbulence high reynolds numerical scaling kurtosis intermittency pdf
site:github.com/OpenRSI-Foundation/physics-commons "PC-5937" solution
https://arxiv.org/abs/2312.14546
Scaling of Low-Order Structure Functions in Homogeneous Turbulence (https://users.ictp.it/~krs/pdf/1996_004.pdf#page=1)
Intermittency Scaling for Mixing and Dissipation in Rotating Stratified Turbulence at the Edge of Instability (https://repository.library.noaa.gov/view/noaa/58741/noaa_58741_DS1.pdf#page=4)
WAVES IN RANDOM AND COMPLEX MEDIA (https://tacl.tamu.edu/wp-content/uploads/sites/36/2023/02/KD2023.pdf#page=7)
Intermittency Scaling for Mixing and Dissipation in Rotating Stratified Turbulence at the Edge of Instability (https://repository.library.noaa.gov/view/noaa/58741/noaa_58741_DS1.pdf#page=7)
Wave turbulence and intermittency in directional wave fields (https://www.sciencedirect.com/science/article/abs/pii/S0165212518302051)
Nonlinear Processes (https://orfeo.belnet.be/bitstream/handle/internal/3143/Voitenko%282011%29.pdf?sequence=1#page=4)
Intermittency Scaling for Mixing and Dissipation in Rotating Stratified Turbulence at the Edge of Instability (https://repository.library.noaa.gov/view/noaa/58741/noaa_58741_DS1.pdf#page=6)
Spectrum of kinetic-Alfvén-wave turbulence: intermittency or tearing mediation? (https://academic.oup.com/mnras/article/524/4/5468/7234340)
````

## 2027-01-02 00:05:53 UTC · Inspect source

````text
https://arxiv.org/pdf/2312.14546 (kurtosis, spectrum, weak)
````

## 2027-01-02 00:33:20 UTC · Literature search and source inspection

````text
"modulus increments" magnetic field Gaussian divergence free non Gaussian tails Rayleigh kinetic Alfven weak turbulence intermittency
Galtier weak KAW turbulence non Gaussian intermittency modulus PDF 2026 kurtosis 3/4
10 — S. Galtier and R. Meyrand (https://arxiv.org/pdf/1406.4638#page=10)
Sébastien Galtier - Physics of Wave Turbulence-Cambridge University Press (2023) | PDF (https://www.scribd.com/document/665426263/Sebastien-Galtier-Physics-of-Wave-Turbulence-Cambridge-University-Pres
Intermittency in the not-so-smooth elastic turbulence (https://www.nature.com/articles/s41467-024-48460-5)
16　　　　　　　　　　　　　　　　 S. Galtier and R. Meyrand (https://arxiv.org/pdf/1406.4638#page=16)
Osman et al. (2011); Baner (https://iopscience.iop.org/article/10.3847/2041-8213/ab2fe6/pdf#page=2)
14 — Sébastien Galtier (https://arxiv.org/pdf/1405.4091#page=14)
Publications (https://sebastien-galtier.fr/publi.html)
PREPARED FOR THE U.S. DEPARTMENT OF ENERGY, (https://w3.pppl.gov/theory/bin/pubs/2001/PPPL-3546.pdf#page=64)
````

## 2027-01-02 00:33:30 UTC · Remote CPU check · modulus.py

````text
"""Normal-mixture benchmark and check with independent Gaussian endpoint pairs."""
import numpy as np
from scipy.special import erfc
from scipy.integrate import quad
from math import sqrt, cos, pi, prod
def avg(f):
    return 2/pi*quad(lambda a:f(1+3*cos(2*a)/7),0,pi/2,epsabs=1e-30)[0]
for j in (2,4,6,8,10,12):
    print("moment",j,avg(lambda v:v**(j//2))*prod(range(1,j,2)))
for z in [3,4,5,6,8]:
    print("two sided",z,"mixture, normal",avg(lambda v:erfc(z/sqrt(2*v))),erfc(z/sqrt(2)))
rng=np.random.default_rng(5937)
for r in (.125,.03125,.0078125,.001953125):
    var=r**1.5*np.array([1,2.5])
    stats=[]
    for i in range(48):
        g=rng.standard_normal((2,65536,2))
        d=g[0]*np.sqrt(var)/2
        b=g[1]*np.sqrt(1-var/4)
        x=np.linalg.norm(b+d,axis=1)-np.linalg.norm(b-d,axis=1)
        stats.append([np.mean(x*x)/r**1.5,np.mean(x**4)/np.mean(x*x)**2])
    print("r",r,"variance/r^1.5 and flatness",np.mean(stats,axis=0),"SE",np.std(stats,axis=0,ddof=1)/np.sqrt(len(stats)))
````

## 2027-01-02 00:33:45 UTC · Output · python3 modulus.py

````text
moment 2 1.0
moment 4 3.2755102040816326
moment 6 19.132653061224488
moment 8 164.18549562682216
moment 10 1872.6330174927118
moment 12 26707.3753309633
two sided 3 mixture, normal 0.0044213475940038174 0.0026997960632601918
two sided 4 mixture, normal 0.00023303915476057674 6.334248366623996e-05
two sided 5 mixture, normal 6.699755202694841e-06 5.73303143758389e-07
two sided 6 mixture, normal 1.0189455459822889e-07 1.9731752900754036e-09
two sided 8 mixture, normal 3.279136813330863e-12 1.2441921148543658e-15
r 0.125 variance/r^1.5 and flatness [1.65765649 3.27457814] SE [0.00138674 0.00345198]
r 0.03125 variance/r^1.5 and flatness [1.73449815 3.27228608] SE [0.00162549 0.00365913]
r 0.0078125 variance/r^1.5 and flatness [1.74737771 3.27956018] SE [0.00134068 0.00345014]
r 0.001953125 variance/r^1.5 and flatness [1.74834136 3.27686596] SE [0.0012198  0.00326685]
````

## 2027-01-02 00:34:21 UTC · Manuscript and verification notes

## What the Gaussian null actually predicts

In a perpendicular plane take a centered homogeneous isotropic Gaussian magnetic fluctuation $B$ with the transverse representation from the source, $B_\perp=\hat z\times\nabla_\perp\psi$. First take just the two transverse components. Suppose the longitudinal increment variance $D_L(r)\sim c r^{3/2}$ with logarithmic derivative tending to $3/2$ as the inertial range opens. A shell spectrum proportional to $k^{-5/2}$ between widening cutoffs gives this behavior for scales far from both cutoffs by rescaling the spectral integral (the increment kernel is quadratic at zero and bounded at infinity). Solenoidality yields $D_T=D_L+rD_L'$: contract the derivative of $D_T I+(D_L-D_T)\hat r\hat r^t$ in two dimensions. Thus the limiting variance ratio is $5/2$.

Let $M=(B_1+B_0)/2$, $D=B_1-B_0$ at the two points. Reflection-symmetric covariances make $M,D$ uncorrelated, hence independent. Assume finite nonzero limiting component variance at the outer scale. Exactly,
$$
 |B_1|-|B_0|=\frac{2M\cdot D}{|M+D/2|+|M-D/2|}.
$$
Dividing by $\sqrt{D_L}$ and taking the limit gives the projection of an independent $N(0,\mathrm{diag}(1,5/2))$ onto a uniform direction. The midpoint is nonzero almost surely. Reverse triangle bounds the normalized difference by $|D|/\sqrt{D_L}$, with bounded higher Gaussian moments, giving convergence of every fixed absolute moment. In particular all powers have exponents $3p/4$. No expansion in the reciprocal midpoint norm under an expectation is needed.

In units of its own standard deviation the limit is
$$
 X=Z\sqrt{1+(3/7)\cos(2\Theta)}
$$
for independent standard normal $Z$ and uniform angle $\Theta$. Hence exact collapse coexists with a mixture of variances. Flatness is $3[1+(3/7)^2/2]=321/98$. The full tail is the angular average of $\operatorname{erfc}(z/\sqrt{2V})$ with $V=1+(3/7)\cos(2\Theta)$. At five standard deviations this is about 11.7 times the standard normal probability, at six about 52 times. The twelfth moment is approximately 26707 versus 10395 for a standard normal.

## Which magnetic field is used matters

For the three-component fluctuation include a pressure-balanced parallel component. More generally let the limiting normalized increment be Gaussian with covariance $\Sigma$, independent of the limiting direction $N$ of the midpoint. Then replace $V$ by $N^t\Sigma N/\mathbb E(N^t\Sigma N)$. The excess flatness is exactly $3\operatorname{Var}(V)$. A nondegenerate Gaussian midpoint has full directional support, so unequal transverse variances force positive excess regardless of the parallel variance. This does not prescribe the two-component number for the full vector. A dominant guide field included **inside** the modulus instead concentrates the direction and can suppress the mixture. In a non-Gaussian simulation check conditional increment variances in midpoint-angle bins before interpreting the unconditional tails as intermittency.

## Numerical check and sampling

The script integrates the mixture and independently generates Gaussian endpoint pairs at four separations using component variance one and exact increment variances $(1,2.5)r^{3/2}$. It is a check of two-point laws, not a joint construction across scales. Each separation uses 48 independent batches of 65536 pairs. At the smallest separation the variance divided by $r^{3/2}$ is near 1.75 and flatness near 3.277. A five-sigma tail test with 100 expected exceedances needs about 15 million independent samples even under this heavier null. Counting correlated grid points as independent would overstate precision.

The moment bound controls small midpoint magnitudes. The program uses NumPy and SciPy, a fixed seed and standard errors over independent batches. Extreme tails are integrated directly rather than extrapolated from those samples.

## 2027-01-02 00:39:52 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-5937](https://openrsi.foundation/openrsi-physics/commons/p/PC-005937/)

- [ERMHD variables and PDF test, especially Fig. 4](https://arxiv.org/pdf/2312.14546)
