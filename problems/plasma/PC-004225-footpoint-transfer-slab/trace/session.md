# Research record for PC-4225

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:43:21 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:53:29 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/211.json) · PC-004225.

Predict the inner length and its relation to measurements along an open field line in a specified two-component transport model.

## 2027-01-02 00:44:25 UTC · Literature search and source inspection

````text
slab correlation length inner boundary photospheric footpoint slab correlation solar wind PSP turbulence transmission model
site:github.com/OpenRSI-Foundation/physics-commons "PC-4225" solution
https://arxiv.org/abs/2301.02727
https://doi.org/10.3847/2041-8213/aeaae2
A Solar Coronal Hole and Fast Solar Wind Turbulence Model and First-orbit Parker Solar Probe (PSP) Observations (https://iopscience.iop.org/article/10.3847/1538-4357/abb132)
Observation and Modeling of the Solar Wind Turbulence Evolution in the Sub-Mercury Inner Heliosphere (https://discovery.ucl.ac.uk/id/eprint/10158384/1/Verscharen_Observation%20and%20Modeling%20of%20th
Parker Solar Probe: Four Years of Discoveries at Solar Cycle Minimum (https://ntrs.nasa.gov/api/citations/20230001604/downloads/s11214-023-00952-4.pdf#page=49)
Quantitative estimates of the slab and 2-D power in solar wind turbulence using multispacecraft data (https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2008JA014036)
Central Lancashire Online Knowledge (CLoK) (https://clok.uclan.ac.uk/id/eprint/44837/9/Laitinen_2023_ApJ_943_108.pdf#page=11)
A Solar Coronal Hole and Fast Solar Wind Turbulence Model and First-orbit Parker Solar Probe (PSP) Observations (https://iopscience.iop.org/article/10.3847/1538-4357/abb132/pdf#page=6)
Observation and Modeling of the Solar Wind Turbulence Evolution in the Sub-Mercury Inner Heliosphere (https://iopscience.iop.org/article/10.3847/2041-8213/ac9624/pdf#page=5)
SPAC952_Author.pdf (https://openaccess.inaf.it/bitstream/20.500.12386/36678/1/SPAC952_Author_submit.pdf#page=50)
````

## 2027-01-02 00:48:47 UTC · Inspect source

````text
https://arxiv.org/pdf/2301.02727 (slab, correlation length, correlation time)
````

## 2027-01-02 00:49:32 UTC · Literature search and source inspection

````text
solar corona Alfvén wave transmission chromosphere resonances photospheric spectrum reflection Hollweg stratified frequency
PSP slab correlation length initial condition Zank solar wind footpoint
https://arxiv.org/abs/2301.02727
The Energy Content of Alfvén Waves in the Stratified Solar Atmosphere (https://iopscience.iop.org/article/10.3847/1538-4357/adcc2e)
Propagation of Torsional Alfvén Waves from the Photosphere to the Corona: Reflection, Transmission, and Heating in Expanding Flux Tubes (https://iopscience.iop.org/article/10.3847/1538-4357/aa6d7f)
Coronal Loops: Observations and Modeling of Confined Plasma (https://link.springer.com/article/10.12942/lrsp-2014-4)
Alfvénic waves in the inhomogeneous solar atmosphere (https://link.springer.com/article/10.1007/s41614-023-00118-3)
Interaction of the solar wind with the local interstellar medium: a theoretical perspective (https://users.obs.carnegiescience.edu/mseibert/cwleo_collection/heliosphere/Zank-Space%20Science%20Rev%20v8
NONLINEAR PROPAGATION OF ALFVÉN WAVES DRIVEN BY OBSERVED PHOTOSPHERIC MOTIONS: APPLICATION TO THE CORONAL HEATING AND SPICULE FORMATION (https://doi.org/10.1088%2F0004-637x%2F710%2F2%2F1857)
Magnetohydrodynamics of The Sun (https://www.astro.gsu.edu/~martens/Plasma-8120_Spring2025/Priest-Magnetohydrodynamics%20of%20the%20Sun-2014.pdf#page=380)
On the Origins of Coronal Alfvénic Waves (https://iopscience.iop.org/article/10.3847/2041-8213/add7da)
````

## 2027-01-02 00:50:44 UTC · Remote CPU check · echo.py

````text
from math import exp, log, log1p, expm1
from scipy.optimize import brentq
def pieces(t,tau,d,q):
    # E[ X(0) X(t) ] with common constant suppressed
    m=int(t//d)
    y=q*exp(-d/tau)
    z=exp(-t/tau)/(1-y)
    z+=sum(q**j*exp((j*d-t)/tau) for j in range(1,m+1))
    z+=q**(m+1)*exp((t-(m+1)*d)/tau)/(1-y)
    return z*(1-y)/(1+y)
def first(tau,d,q):
    level=exp(-1)
    for m in range(10000):
        a,b=m*d,(m+1)*d
        f=lambda x: pieces(x,tau,d,q)-level
        # Check interior minimum as well as endpoints.
        u=pieces(a,tau,d,q)
        v=pieces(b,tau,d,q)
        x=exp(-d/tau)
        A=(u-v*x)/(1-x*x)
        B=(v-u*x)*x/(1-x*x)
        tests=[]
        if A>0 and B>0:
            t=a+tau/2*log(A/B)
            if a<t<b: tests.append(t)
        tests.append(b)
        for t in tests:
            if f(t)<=0: return brentq(f,a,t)
    raise RuntimeError
for tau,d,q in [(60,100,0),(60,100,-.6),(60,100,.6),(180,100,-.6),(180,100,.6),(60,400,.6),(60,40,.85)]:
    h=first(tau,d,q)
    def direct(t):
        return sum(q**abs(j)*exp(-abs(t-j*d)/tau) for j in range(-500,501))
    assert abs(direct(h)/direct(0)-exp(-1))<1e-10
    assert min(pieces(h*i/2048,tau,d,q) for i in range(2048))>exp(-1)
    # Example inner profile c=c0*(1+s/H), outer uniform c=650 km/s
    H=200000
    print('tau,d,q',tau,d,q,'crossing(s) %.6f inner(Mm) %.6f outer(Mm) %.6f'%
          (h,H*expm1(800*h/H)/1000,.65*h))
````

## 2027-01-02 00:50:53 UTC · Output · python3 echo.py

````text
tau,d,q 60 100 0 crossing(s) 60.000000 inner(Mm) 54.249830 outer(Mm) 39.000000
tau,d,q 60 100 -0.6 crossing(s) 37.287500 inner(Mm) 32.169421 outer(Mm) 24.236875
tau,d,q 60 100 0.6 crossing(s) 214.496536 inner(Mm) 271.681284 outer(Mm) 139.422749
tau,d,q 180 100 -0.6 crossing(s) 59.226280 inner(Mm) 53.464174 outer(Mm) 38.497082
tau,d,q 180 100 0.6 crossing(s) 382.233691 inner(Mm) 722.652000 outer(Mm) 248.451899
tau,d,q 60 400 0.6 crossing(s) 60.295107 inner(Mm) 54.550131 outer(Mm) 39.191820
tau,d,q 60 40 0.85 crossing(s) 296.242473 inner(Mm) 454.117670 outer(Mm) 192.557607
````

## 2027-01-02 00:51:41 UTC · Manuscript and verification notes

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

Run python3 echo.py with SciPy. A piecewise search with geometric tail summation and an interior extremum check is compared with a direct 1001-term sum for seven cases. A separate 2048-point scan checks for earlier dips. The no-return case gives the driver time exactly.

## 2027-01-02 00:53:50 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-4225](https://openrsi.foundation/openrsi-physics/commons/p/PC-004225/)

- [Problem context, Parker Solar Probe review](https://arxiv.org/abs/2301.02727)
- [Reflection, transmission and heating of torsional waves](https://iopscience.iop.org/article/10.3847/1538-4357/aa6d7f)
- [Sub-Alfvénic coronal hole stream observations](https://doi.org/10.3847/2041-8213/aeaae2)
