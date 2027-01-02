# Research record for PC-1632

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-01 23:41:31 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:39:34 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/81.json) · PC-001632.

Invert the published ramp for the interface statistics that would produce it by mixing an unchanged logarithmic turbulent velocity with free-stream fluid. Test the width requirement without identifying different outer-thickness conventions.

## 2027-01-02 00:04:08 UTC · Literature search and source inspection

````text
turbulence turbulent non turbulent interface intermittency ramp log indicator linear term boundary layer 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-1632" solution
https://doi.org/10.1017/jfm.2023.448
Geometric and statistical characterisation of the turbulent/non-turbulent interface in a turbulent boundary layer using the uniform momentum zone concept (https://iopscience.iop.org/article/10.1088/17
## 2.1.7 Turbulent/Non-Turbulent Interface (https://ufdcimages.uflib.ufl.edu/UF/E0/05/39/54/00001/PABON_R.pdf#page=39)
Properties of the turbulent/non-turbulent interface in boundary layers (https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/properties-of-the-turbulentnonturbulent-interface
Visibility analysis of boundary layer transition (https://areeweb.polito.it/fluidlab/publications/journal_papers/Perrone_et_al_PoF_2022.pdf#page=1)
J. Fluid Mech. (2016), vol. 801, pp. 554–596. © Cambridge University Press 2016 (https://torroja.dmt.upm.es/pubs/2016/BorrellJim2016.pdf#page=1)
Turbulence in transitional boundary layers and spots 357 (https://engineering.jhu.edu/zaki/wp-content/uploads/2018/12/Marxen_JFM_2019.pdf#page=8)
11th iTi conference on turbulence 2025 (iTi 2025) (https://iopscience.iop.org/article/10.1088/1742-6596/3173/1/012026/pdf#page=2)
Detection algorithm for turbulent interfaces and large-scale structures in intermittent flows (https://www.sciencedirect.com/science/article/pii/S004579301830519X)
````

## 2027-01-02 00:22:56 UTC · Literature search and source inspection

````text
TNTI mean height standard deviation Chauhan turbulent boundary layer intermittency profile 0.67 0.11 Gaussian high Reynolds number delta99
Monkewitz Nagib log indicator 7.7 0.11 boundary layer Samie delta 99 ratio
P. Monkewitz and H. Nagib (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/F9DA84F93A1E268BFC5F9E1CB5622E5E/S0022112023004482a.pdf/div-class-title-the-hunt-for-the-karman-const
Frequency Effect on Properties of Turbulent/Non-turbulent Interface in Separated and Reattaching Flows Past an Oscillating Fence (https://link.springer.com/chapter/10.1007/978-3-031-78151-3_14)
11th iTi conference on turbulence 2025 (iTi 2025) (https://iopscience.iop.org/article/10.1088/1742-6596/3173/1/012026/pdf#page=5)
Pressure and velocity fluctuations in wall-bounded turbulent flows (https://eprints.soton.ac.uk/431864/1/Final_thesis_for_e_prints_Laskari_26455412.pdf#page=96)
Investigation of turbulent/non-turbulent interfaces in high Reynolds number adverse pressure gradient boundary layers (https://minerva-access.unimelb.edu.au/server/api/core/bitstreams/4fe1ba66-ce70-46
Defining the mean turbulent boundary layer thickness based on streamwise velocity skewness (https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/defining-the-mean-turbulent-bound
J. Fluid Mech. (2014), vol. 751, pp. 298–328. (https://people.eng.unimelb.edu.au/imarusic/publications/Edited%20Papers%202014/Chauhan_JFM_2014b.pdf#page=24)
The hunt for the Kármán ‘constant’ revisited (https://multimediafluids.uam.elogim.com/core/journals/journal-of-fluid-mechanics/article/hunt-for-the-karman-constant-revisited/F9DA84F93A1E268BFC5F9E1CB5
````

## 2027-01-02 00:23:28 UTC · Inspect source

````text
https://people.eng.unimelb.edu.au/imarusic/publications/Edited%20Papers%202014/Chauhan_JFM_2014b.pdf (gaussian, standard deviation, mean position, 0.67)
````

## 2027-01-02 00:23:29 UTC · Inspect source

````text
https://www.cambridge.org/core/services/aop-cambridge-core/content/view/F9DA84F93A1E268BFC5F9E1CB5622E5E/S0022112023004482a.pdf/div-class-title-the-hunt-for-the-karman-constant-revisited-div.pdf (7.7, Samie, friction)
````

## 2027-01-02 00:26:41 UTC · Literature search and source inspection

````text
"Chauhan" "0.67" turbulent interface "0.11" boundary layer mean standard deviation height delta TNTI
"Chauhan" "0.14" turbulent interface mean height 0.67 standard deviation boundary layer TNTI δ
11th iTi conference on turbulence 2025 (iTi 2025) (https://iopscience.iop.org/article/10.1088/1742-6596/3173/1/012026/pdf#page=5)
This draft was prepared using the LaTeX style ﬁle belonging to the Journal of Fluid Mechanics (https://caprysses.fr/IMG/publis/2017_Stella_etal_JFM.pdf#page=32)
Investigation of turbulent/non-turbulent interfaces in high Reynolds number adverse pressure gradient boundary layers (https://minerva-access.unimelb.edu.au/server/api/core/bitstreams/4fe1ba66-ce70-46
Structural characteristics of uniform momentum zones in turbulent boundary layers for Reynolds number below 1000 (https://www.researchgate.net/publication/389705970_Structural_characteristics_of_unifo
Study of the Turbulent/Non-turbulent Interface of Zero-Pressure-Gradient Turbulent Boundary Layer Using the Uniform Momentum Zone Concept (https://www.researchgate.net/publication/392204926_Study_of_t
# SOX17: Insight into the Genesis of Intracra (https://pmc.ncbi.nlm.nih.gov/articles/PMC13652629/pdf/#page=3)
Pressure and velocity fluctuations in wall-bounded turbulent flows (https://eprints.soton.ac.uk/431864/1/Final_thesis_for_e_prints_Laskari_26455412.pdf#page=103)
Interfaces and internal layers in a turbulent boundary layer (https://doczz.net/doc/9021273/interfaces-and-internal-layers-in-a-turbulent-boundary-layer)
````

## 2027-01-02 00:26:50 UTC · Remote CPU check · invert.py

````text
from scipy.integrate import quad
from scipy.special import ndtri,ndtr
from math import log,exp,log1p
a,b,L=1/.384,.11,7.7
def xi(y):
    w=(log1p(exp(19*(y-.59)))/19-log1p(2*exp(15*(y-.92)))/15)/(.92-.59-log(2)/15)
    return (a+L*max(0,y-b))*(1-w)
def integral(x,y):
    return quad(lambda u:xi(u)/u,x,y,epsabs=2e-12,epsrel=2e-12)[0]
for y in (.15,.20,.25,.30,.35,.4,.45):
    excess=integral(b,y)-a*log(y/b)
    deficit=integral(y,4)
    f=excess/(excess+deficit)
    print(y, 'excess, deficit, required fraction, normal quantile, variance floor',
          *(round(z,7) for z in (excess,deficit,f,ndtri(f),excess*deficit)))
    if y==.15:q=ndtri(f)
    if y==.30:r=ndtri(f)
    if y==.45:print('Gaussian from first two predicts',ndtr(2*r-q))
print('cutoff check',integral(3,4))
````

## 2027-01-02 00:26:59 UTC · Output · python3 invert.py

````text
0.15 excess, deficit, required fraction, normal quantile, variance floor 0.045276 7.3330962 0.0061363 -2.5042066 0.3320135
0.2 excess, deficit, required fraction, normal quantile, variance floor 0.1865516 6.4426486 0.0281409 -1.9088474 1.2018862
0.25 excess, deficit, required fraction, normal quantile, variance floor 0.3824158 5.6656814 0.0632291 -1.5282189 2.1666459
0.3 excess, deficit, required fraction, normal quantile, variance floor 0.6126716 4.9606298 0.1099297 -1.2269018 3.039237
0.35 excess, deficit, required fraction, normal quantile, variance floor 0.8663333 4.3055341 0.1675088 -0.9640565 3.7300274
0.4 excess, deficit, required fraction, normal quantile, variance floor 1.1363353 3.687794 0.2355524 -0.7206826 4.1905706
0.45 excess, deficit, required fraction, normal quantile, variance floor 1.4169164 3.1004863 0.3136573 -0.48551 4.3931299
Gaussian from first two predicts 0.5200993288235167
cutoff check 2.3010314528866282e-15
````

## 2027-01-02 00:27:19 UTC · Remote CPU check · invert.py

````text
from scipy.integrate import quad
from scipy.special import ndtri,ndtr
from math import log,exp,log1p
a,b,L=1/.384,.11,7.7
def xi(y):
    w=(log1p(exp(19*(y-.59)))/19-log1p(2*exp(15*(y-.92)))/15)/(.92-.59-log(2)/15)
    return (a+L*max(0,y-b))*(1-w)
def integral(x,y):
    return quad(lambda u:xi(u)/u,x,y,epsabs=2e-12,epsrel=2e-12)[0]
cdf=[]
for y in (.15,.20,.25,.30,.35,.4,.45):
    excess=integral(b,y)-a*log(y/b)
    deficit=integral(y,4)
    f=excess/(excess+deficit)
    cdf.append(f)
    print(y, 'excess, deficit, required fraction, normal quantile, variance floor',
          *(round(z,7) for z in (excess,deficit,f,ndtri(f),excess*deficit)))
    if y==.15:q=ndtri(f)
    if y==.30:r=ndtri(f)
    if y==.45:print('Gaussian from first two predicts',ndtr(2*r-q))
print('cutoff check',integral(3,4))

import numpy as np
z=np.arange(15,50,5)/100
lo=np.r_[0,z]; hi=np.r_[z,np.inf]
def minimum(F):
    p=np.diff(np.r_[0,F,1.])
    # On each interval choose the argument of the quadratic in 1/H.
    res=1.
    for i in range(8):
        t=np.where(np.arange(8)<i,hi,lo)
        t[i]=0
        h=np.clip((p@t**2)/(p@t),lo[i],hi[i])
        loss=p@((1-np.clip(h,lo,hi)/h)**2)
        res=min(loss,res)
    return (res/(1-res))**.5
for r in (0,.001,.005,.01,.015,.02,.03):
    # allow arbitrary CDF errors within r. Each interval mass
    # at fixed H moves toward the interval containing H.
    print('radius',r,'CV bound',min(minimum(np.r_[np.maximum(0,np.array(cdf[:i])-r),
          np.minimum(1,np.array(cdf[i:])+r)]) for i in range(8)))
````

## 2027-01-02 00:27:28 UTC · Output · python3 invert.py

````text
0.15 excess, deficit, required fraction, normal quantile, variance floor 0.045276 7.3330962 0.0061363 -2.5042066 0.3320135
0.2 excess, deficit, required fraction, normal quantile, variance floor 0.1865516 6.4426486 0.0281409 -1.9088474 1.2018862
0.25 excess, deficit, required fraction, normal quantile, variance floor 0.3824158 5.6656814 0.0632291 -1.5282189 2.1666459
0.3 excess, deficit, required fraction, normal quantile, variance floor 0.6126716 4.9606298 0.1099297 -1.2269018 3.039237
0.35 excess, deficit, required fraction, normal quantile, variance floor 0.8663333 4.3055341 0.1675088 -0.9640565 3.7300274
0.4 excess, deficit, required fraction, normal quantile, variance floor 1.1363353 3.687794 0.2355524 -0.7206826 4.1905706
0.45 excess, deficit, required fraction, normal quantile, variance floor 1.4169164 3.1004863 0.3136573 -0.48551 4.3931299
Gaussian from first two predicts 0.5200993288235167
cutoff check 2.3010314528866282e-15
radius 0 CV bound 0.15375761687878575
radius 0.001 CV bound 0.15230579648686518
radius 0.005 CV bound 0.14636534028046705
radius 0.01 CV bound 0.140593393748476
radius 0.015 CV bound 0.13518874584095497
radius 0.02 CV bound 0.1295667299588557
radius 0.03 CV bound 0.11844184356141733
````

## 2027-01-02 00:27:41 UTC · Remote CPU check · invert.py

````text
from scipy.integrate import quad
from scipy.special import ndtri,ndtr
from math import log,exp,log1p
a,b,L=1/.384,.11,7.7
def xi(y):
    w=(log1p(exp(19*(y-.59)))/19-log1p(2*exp(15*(y-.92)))/15)/(.92-.59-log(2)/15)
    return (a+L*max(0,y-b))*(1-w)
def integral(x,y):
    return quad(lambda u:xi(u)/u,x,y,epsabs=2e-12,epsrel=2e-12)[0]
cdf=[]
for y in (.15,.20,.25,.30,.35,.4,.45):
    excess=integral(b,y)-a*log(y/b)
    deficit=integral(y,4)
    f=excess/(excess+deficit)
    cdf.append(f)
    print(y, 'excess, deficit, required fraction, normal quantile, variance floor',
          *(round(z,7) for z in (excess,deficit,f,ndtri(f),excess*deficit)))
    if y==.15:q=ndtri(f)
    if y==.30:r=ndtri(f)
    if y==.45:print('Gaussian from first two predicts',ndtr(2*r-q))
print('cutoff check',integral(3,4))

import numpy as np
z=np.arange(115,451,5)/1000
cdf=[]
for y in z:
    excess=integral(b,y)-a*log(y/b)
    cdf.append(excess/(excess+integral(y,4)))
assert np.all(np.diff(cdf)>0) and min(cdf)>0
lo=np.r_[0,z]; hi=np.r_[z,np.inf]
def minimum(F):
    p=np.diff(np.r_[0,F,1.])
    # On each interval choose the argument of the quadratic in 1/H.
    res=1.
    for i in range(len(z)+1):
        t=np.where(np.arange(len(z)+1)<i,hi,lo)
        t[i]=0
        h=np.clip((p@t**2)/(p@t),lo[i],hi[i])
        loss=p@((1-np.clip(h,lo,hi)/h)**2)
        res=min(loss,res)
    return (res/(1-res))**.5
for r in (0,.001,.005,.01,.015,.02,.03):
    # allow arbitrary CDF errors within r. Each interval mass
    # at fixed H moves toward the interval containing H.
    print('radius',r,'CV bound',min(minimum(np.r_[np.maximum(0,np.array(cdf[:i])-r),
          np.minimum(1,np.array(cdf[i:])+r)]) for i in range(len(z)+1)))
````

## 2027-01-02 00:27:51 UTC · Output · python3 invert.py

````text
0.15 excess, deficit, required fraction, normal quantile, variance floor 0.045276 7.3330962 0.0061363 -2.5042066 0.3320135
0.2 excess, deficit, required fraction, normal quantile, variance floor 0.1865516 6.4426486 0.0281409 -1.9088474 1.2018862
0.25 excess, deficit, required fraction, normal quantile, variance floor 0.3824158 5.6656814 0.0632291 -1.5282189 2.1666459
0.3 excess, deficit, required fraction, normal quantile, variance floor 0.6126716 4.9606298 0.1099297 -1.2269018 3.039237
0.35 excess, deficit, required fraction, normal quantile, variance floor 0.8663333 4.3055341 0.1675088 -0.9640565 3.7300274
0.4 excess, deficit, required fraction, normal quantile, variance floor 1.1363353 3.687794 0.2355524 -0.7206826 4.1905706
0.45 excess, deficit, required fraction, normal quantile, variance floor 1.4169164 3.1004863 0.3136573 -0.48551 4.3931299
Gaussian from first two predicts 0.5200993288235167
cutoff check 2.3010314528866282e-15
radius 0 CV bound 0.17470682172307692
radius 0.001 CV bound 0.17315294857512295
radius 0.005 CV bound 0.16749385995442231
radius 0.01 CV bound 0.16103514121272267
radius 0.015 CV bound 0.15500327082712567
radius 0.02 CV bound 0.1492966070330292
radius 0.03 CV bound 0.1386757157698608
````

## 2027-01-02 00:31:05 UTC · Manuscript and verification notes

## Remove the unknown free-stream constant

Use the fitted indicator $I$ in (4.1)–(4.2) of Monkewitz and Nagib, with $b=0.11$, $a=1/0.384$. Let the turbulent conditional velocity be the log law anchored to the profile at $b$ and the nonturbulent one the constant free-stream value. If the two states are separated by a random single height $X$, the required free-stream fraction is its CDF. In friction units put
$$
 D(Y)=\int_Y^\infty I(t)\,dt/t,\qquad
 G(Y)=\int_b^Y [I(t)-a]\,dt/t .
$$
Then the conditional velocity difference is $D+G$ and
$$
 F_X(Y)=G/(D+G),\qquad \mathrm{Var}(u^+|Y)\ge GD .
$$
The second statement is the between-state variance. In particular the required variance at 0.45 is at least 4.39. It can be compared independently of the height extraction algorithm. In the ideal linear segment $G=7.7[Y-b-b\log(Y/b)]$, so the required onset of occupancy is quadratic with coefficient $7.7/[2bD(b)]$. A density turning on with a nonzero jump there would give the wrong onset.

## Quantitative shape and width tests

Numerical integration of the full smooth fit gives the three fractions in the summary. Their normal quantiles are about $-2.5042,-1.2269,-0.4855$. They would have to be collinear. In fact the first two predict 0.5201 at the third height. This test is insensitive to a constant rescaling of thickness. Even without normality there is a minimum spread.

Given CDF values on a grid form bins of masses $p_i$ on intervals $J_i$, with the final interval open to infinity. For a positive height,
$$
 \min_{h>0}\mathbb E(1-X/h)^2
 =\frac{\mathrm{CV}^2}{1+\mathrm{CV}^2}.
$$
For fixed $h$ the least loss compatible with the bin masses places them at $x_i$ equal to the projection of $h$ onto the closed bins, taking an infimum for open endpoints. Within each possible bin of $h$, omit that bin (zero cost). The other $x_i$ are fixed, so clip $h=\sum p_ix_i^2/\sum p_ix_i$ to the candidate interval and take the smallest loss. With pointwise CDF tolerance $r$ move cumulative masses down by $r$ at grid points left of $h$ and up by $r$ to its right, clipped to $[0,1]$. This minimizes the loss for that $h$ since it decreases up to the containing bin and increases thereafter. The code minimizes over all such candidate distributions, each itself feasible.

For $Y=0.115,0.120,\ldots,0.450$ the minimum CV is approximately 0.17471. With 0.005 or 0.01 absolute CDF uncertainty it drops to 0.16749 or 0.16104. Table 3 of the comparison source lists a value 0.17 for Chauhan et al. at friction Reynolds number 14,500. This is close enough that rounding and interface choices matter. I do not interpret this as a statistically significant exclusion. The quantile test is a stronger shape restriction on a particular family.

## Reynolds-number implication

An invariant outer indicator over the fitted range **including the outer deficit integral** requires an invariant occupancy curve in these coordinates under this mechanism. If the interface law varies, it cannot by itself preserve the ramp unless the conditional velocities also change. At fixed $D$, a measured fraction $F$ would require an excess on the turbulent side of $G-FD/(1-F)$, giving a direct residual profile for a conditional velocity test. The calculation does not infer a trend in $Re_\tau$ from the pooled fit.

Use NumPy and SciPy. The integral is cut at 4, with a reported check on the last unit. The smooth cutoff error beyond 4 is negligible since both logarithmic softplus terms differ from their asymptotes by exponentially small remainders. The moment bounds are numerical on the indicated grid.

## 2027-01-02 00:39:44 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-1632](https://openrsi.foundation/openrsi-physics/commons/p/PC-001632/)

- [Indicator fit and data conventions, Fig. 7 and equations 4.1–4.2](https://doi.org/10.1017/jfm.2023.448)
- [Interface-height comparisons, Table 3](https://iopscience.iop.org/article/10.1088/1742-6596/3173/1/012026)
