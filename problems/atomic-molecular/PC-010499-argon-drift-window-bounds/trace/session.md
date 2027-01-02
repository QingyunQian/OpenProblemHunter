# Research record for PC-10499

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:02:58 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 01:01:15 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/524.json) · PC-010499.

Test how far energy dependence alone can go in the two overlapping Doppler windows. Give a distribution-level diagnostic for a joint reanalysis.

## 2027-01-02 00:04:25 UTC · Literature search and source inspection

````text
positronium argon momentum transfer cross section phase shift thermalization 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-10499" solution
https://journals.aps.org/pra/abstract/10.1103/PhysRevA.67.022504
https://doi.org/10.1088/1742-6596/618/1/012010
PRL 119, 203403 (2017) (https://pureadmin.qub.ac.uk/ws/portalfiles/portal/138256750/PositronGases.pdf#page=2)
Convergent close-coupling calculations of positron scattering from neon and argon (https://link.springer.com/article/10.1140/epjd/s10053-024-00809-7)
Formation and scattering of positronium from (https://discovery.ucl.ac.uk/id/eprint/10170059/2/Thesis%20-%20Donovan%20Michael%20Newson%20-%20718169%20-%20Final.pdf#page=70)
Positron scattering from neon and argon (https://link.springer.com/article/10.1140/epjd/s10053-024-00812-y)
Positron transport and cooling with <math xmlns="http://www.w3.org/1998/Math/MathML"><msub><mi>CF</mi><mn>4</mn></msub></math> in an inhomogeneous magnetic field (https://journals.aps.org/prresearch/a
Momentum-transfer cross sections for slow positronium–gas collisions (https://iopscience.iop.org/article/10.1088/0953-4075/36/20/011)
Positron cooling and annihilation in noble gas atoms (https://link.aps.org/pdf/10.1103/PhysRevLett.119.203403#page=2)
c:\koji\thesis\thesis\dis_b.dvi (https://positrons.ucsd.edu/papers/IwataThesis.pdf#page=32)
````

## 2027-01-02 00:43:21 UTC · Literature search and source inspection

````text
"Positronium" "Swann" argon 1.9 momentum thermalisation effective pseudospectrum Doppler cross sections Sano 2023 Skalsey positronium cooling
"Kinetic energy of Ps" Ar "0.019" eV thermalization Sano
https://journals.aps.org/pra/abstract/10.1103/PhysRevA.107.042802
Issue 1 - Volume 618 - Journal of Physics: Conference Series - IOPscience (https://iopscience.iop.org/issue/1742-6596/618/1)
11th International Workshop on Positron and Positronium Chemistry (PPC-11) (https://iopscience.iop.org/article/10.1088/1742-6596/618/1/012010/pdf#page=4)
Many-body theory of positronium scattering and pickoff annihilation in (https://pure.qub.ac.uk/files/443058851/Many_body_theory_of_positronium_scattering_and_pickoff_annihilation_in_noble_gas_atoms.pd
11th International Workshop on Positron and Positronium Chemistry (PPC-11) (https://iopscience.iop.org/article/10.1088/1742-6596/618/1/012010/pdf#page=2)
Many-body theory of positronium scattering and pickoff annihilation in (https://pure.qub.ac.uk/files/443058851/Many_body_theory_of_positronium_scattering_and_pickoff_annihilation_in_noble_gas_atoms.pd
Many-body theory of positronium scattering and pickoff annihilation in noble-gas atoms (https://journals.aps.org/pra/abstract/10.1103/PhysRevA.107.042802)
Calculations of positronium-atom scattering using a spherical cavity (https://pureadmin.qub.ac.uk/ws/portalfiles/portal/139934746/Ps_noble_vdw1.pdf#page=2)
Many-body theory of positronium scattering and pickoff annihilation in (https://pure.qub.ac.uk/files/443058851/Many_body_theory_of_positronium_scattering_and_pickoff_annihilation_in_noble_gas_atoms.pd
````

## 2027-01-02 00:43:30 UTC · Remote CPU check · thresholds.py

````text
from math import log,expm1
from scipy.optimize import brentq
def integral(a,b,p):
    s=p-.5
    return a**s*expm1(s*log(b/a))/s if s else log(b/a)
def norm(a,b,p):
    return integral(a,b,p)/integral(a,b,0)
a,b=.88,2.05
c,d=1.,3.9
for x,y in [(6.5,1.9),(5.2,2.9),(7.8,.9)]:
    p=brentq(lambda s:norm(c,d,s)/norm(a,b,s)-x/y,0,12)
    A=x*norm(a,b,p)
    z=integral(b,d,0)/(integral(c,d,0)/y-integral(a,b,0)/x)
    print('inputs',x,y,'max tail harmonic mean',z,'least decline',p,'amplitude',A,'at 3.9',A/d**p)
    assert abs(A/norm(c,d,p)-y)<1e-8
    # For a candidate velocity-independent floor, what ratio could the allowed slope supply?
for s in (.5,1,1.5,2,2.5,3):
    print("p",s,"max ratio",norm(c,d,s)/norm(a,b,s))
````

## 2027-01-02 00:43:39 UTC · Output · python3 thresholds.py

````text
inputs 6.5 1.9 max tail harmonic mean 0.9449211926588884 least decline 2.6859704840299625 amplitude 16.36714960182615 at 3.9 0.4230492830871701
inputs 5.2 2.9 max tail harmonic mean 1.929672105514135 least decline 1.4390167911157496 amplitude 8.100070891970827 at 3.9 1.1427123621242927
inputs 7.8 0.9 max tail harmonic mean 0.3830843307559804 least decline 4.2594758267907435 amplitude 40.19428930129192 at 3.9 0.12205032728791175
p 0.5 max ratio 1.1983680186922363
p 1 max ratio 1.470327353930473
p 1.5 max ratio 1.845670848410056
p 2 max ratio 2.3655414916923276
p 2.5 max ratio 3.0866167772045303
p 3 max ratio 4.086890711472548
````

## 2027-01-02 00:53:44 UTC · Inspect source

````text
https://arxiv.org/pdf/2105.06749 (TABLE, argon, Skalsey)
````

## 2027-01-02 00:53:45 UTC · Inspect source

````text
https://iopscience.iop.org/article/10.1088/1742-6596/618/1/012010/pdf (table 1, 5.0, ns)
````

## 2027-01-02 00:54:23 UTC · Check effective range parameterization

````text
https://arxiv.org/pdf/2105.06749 Appendix, Table V
````

## 2027-01-02 00:54:40 UTC · Remote CPU check · thresholds.py

````text
from math import log,expm1
from scipy.optimize import brentq
def integral(a,b,p):
    s=p-.5
    return a**s*expm1(s*log(b/a))/s if s else log(b/a)
def norm(a,b,p):
    return integral(a,b,p)/integral(a,b,0)
a,b=.88,2.05
c,d=1.,3.9
for x,y in [(6.5,1.9),(5.2,2.9),(7.8,.9)]:
    p=brentq(lambda s:norm(c,d,s)/norm(a,b,s)-x/y,0,12)
    A=x*norm(a,b,p)
    z=integral(b,d,0)/(integral(c,d,0)/y-integral(a,b,0)/x)
    print('inputs',x,y,'max tail harmonic mean',z,'least decline',p,'amplitude',A,'at 3.9',A/d**p)
    assert abs(A/norm(c,d,p)-y)<1e-8

for s in (.5,1,1.5,2,2.5,3):
    print("p",s,"max ratio",norm(c,d,s)/norm(a,b,s))
from math import sqrt, atan2, pi, sin
from scipy.integrate import quad
# Swann et al., arXiv 2105.06749, App. B, Table V, Ar column
def cross(E,L):
    k=sqrt(4*E/27.211386)
    phase=[atan2(k,-.506+.772*k*k),
           -2.16*k**3/(1+.439*k**2+.94*k**4),
           (3.46*k**4-5.78*k**5)/(1+11.7*k**6),0]
    return 4*pi*(.5291772109/k)**2*sum(i*sin(phase[i]-phase[i-1])**2 for i in range(1,L+1))
for L in [2,3]:
    for u,v in [(a,b),(c,d),(b,d)]:
        t=quad(lambda x:x**(-1.5)/cross(x,L),u,v,epsabs=1e-12)[0]
        alt=quad(lambda y:2/cross(y**(-2),L),v**(-.5),u**(-.5))[0]
        assert abs(t-alt)<1e-10
        print("channels",L,"E",u,v,"harmonic mean",integral(u,v,0)/t)
    print('points',[(e,cross(e,L)) for e in [0.01,.3,.88,1.,2.05,3.9]])
````

## 2027-01-02 00:54:50 UTC · Output · python3 thresholds.py

````text
inputs 6.5 1.9 max tail harmonic mean 0.9449211926588884 least decline 2.6859704840299625 amplitude 16.36714960182615 at 3.9 0.4230492830871701
inputs 5.2 2.9 max tail harmonic mean 1.929672105514135 least decline 1.4390167911157496 amplitude 8.100070891970827 at 3.9 1.1427123621242927
inputs 7.8 0.9 max tail harmonic mean 0.3830843307559804 least decline 4.2594758267907435 amplitude 40.19428930129192 at 3.9 0.12205032728791175
p 0.5 max ratio 1.1983680186922363
p 1 max ratio 1.470327353930473
p 1.5 max ratio 1.845670848410056
p 2 max ratio 2.3655414916923276
p 2.5 max ratio 3.0866167772045303
p 3 max ratio 4.086890711472548
channels 2 E 0.88 2.05 harmonic mean 9.364453429650132
channels 2 E 1.0 3.9 harmonic mean 8.470696305483898
channels 2 E 2.05 3.9 harmonic mean 7.509273127571969
points [(0.01, 13.68276252305346), (0.3, 12.138640415382548), (0.88, 10.202004350976782), (1.0, 9.939914128720357), (2.05, 8.404943369773138), (3.9, 6.577343268783013)]
channels 3 E 0.88 2.05 harmonic mean 9.409151073212689
channels 3 E 1.0 3.9 harmonic mean 8.515534870635026
channels 3 E 2.05 3.9 harmonic mean 7.553417939440868
points [(0.01, 13.682762874711518), (0.3, 12.143199235300846), (0.88, 10.243460767748266), (1.0, 9.988138351033083), (2.05, 8.418602036593228), (3.9, 6.7395272529627865)]
````

## 2027-01-02 00:55:41 UTC · Manuscript and verification notes

## What is being averaged?

For Ps mass $m$, stationary targets of mass $M$ and density $n$, the fractional energy loss in one elastic collision is $2mM(1-\cos\theta)/(m+M)^2$ with the CM angle. Neglect recoil fluctuations and target thermal motion. The deterministic drift is then

$$
\dot E=-C E^{3/2}\sigma_m(E),\quad
C=n\sqrt{2/m}\,2mM/(m+M)^2 .
$$

Define $J_p(a,b)=\int_a^b E^{p-3/2}dE$ and $H(a,b)$ as the constant cross section giving the same transit time from $b$ to $a$. In consistent units

$$
\frac{J_0(a,b)}{H(a,b)}=\int_a^b\frac{dE}{E^{3/2}\sigma_m(E)} .
$$

Each experiment has its own $C$ which has already divided out. Set $(a,b,c,d)=(0.88,2.05,1,3.9)$ with energy in eV and $(x,y)=(H(a,b),H(c,d))$. The overlap contribution on $[c,b]$ is at most $J_0(a,b)/x$. Hence, for positive denominator,

$$
H(b,d)\ \le\ \frac{J_0(b,d)}{J_0(c,d)/y-J_0(a,b)/x}.
$$

This is sharp without smoothness constraints. Make the transit contribution on $[a,c]$ arbitrarily small and take constant reciprocal cross sections on the other two pieces to supply the required times. The central values 6.5 and 1.9 give 0.94492 in square angstroms. The rectangular uncertainty box has its maximum at 5.2 and 2.9 giving 1.92967. This box is a sensitivity check with no assumed joint coverage probability.

## A sharp shape requirement without assuming a power law

If $-d\log\sigma_m/d\log E\le p$ throughout (assume log absolute continuity), then $h(E)=1/(E^p\sigma_m)$ is nonincreasing. The weight $E^{p-3/2}$ normalized on $[c,d]$ stochastically dominates the same weight on $[a,b]$. This follows by first removing the low-only interval and then adjoining the high-only one. Thus the second expectation of $h$ cannot exceed the first and

$$
\frac{x}{y}\le \frac{J_p(c,d)/J_0(c,d)}{J_p(a,b)/J_0(a,b)} .
$$

The log derivative of the right side in $p$ is the strictly positive difference of weighted mean log energies. Equality is attained by $\sigma_m=A E^{-p}$. The least possible upper slope bound is 2.68597 centrally and 1.43902 at the favorable corner. For the central pair $A=16.36715$ with the above units. One can smoothly bend this function to a constant below 0.3 eV consistent with the broad low-energy datum. The summaries alone therefore allow a common curve within this surrogate, though a very steep one.

## Test against scattering theory

I used the Ar column of Swann et al., Appendix B, Table V (arXiv version linked below), with $K=\sqrt{4E/27.211386}$ in atomic units. The adjacent partial-wave formula following from the Legendre recurrence for the cosine weight is

$$
\sigma_m=\frac{4\pi a_0^2}{K^2}\sum_{j=1}^\infty j\sin^2(\delta_j-\delta_{j-1}).
$$

The first two **differences** involve only S, P and D and give a pointwise lower bound since every remaining term is nonnegative. Taking the weighted harmonic mean preserves this ordering. Holding the tabulated fits exact gives the following values in square angstroms.

| energy interval in eV | lower bound from two differences | setting all waves above D to zero |
|---|---:|---:|
| 0.88 to 2.05 | 9.3645 | 9.4092 |
| 1 to 3.90 | 8.4707 | 8.5155 |
| 2.05 to 3.90 | 7.5093 | 7.5534 |

Thus even freely changing the higher waves cannot cure the tail discrepancy at fixed low phase shifts under this interpretation. The bound does not include uncertainty of the three fits or of the interaction used to obtain them.

## Separate the initial distribution from the drift

For an isotropic ensemble with speed density $p(v,t)$, the deconvolved line in line-of-sight velocity units has density $g(w,t)=\int_{|w|}^\infty p(v,t)/(2v)\,dv$ to first order in $v/c_{\rm light}$. Thus $p(v,t)=-2v\,\partial_w g(v,t)$ at $v>0$. An energy quantile $E_q(t)$ of this population follows the same ODE for every rank under deterministic drift with energy-independent survival and no continuing source, by order preservation. The observable $-\dot E_q/(C E_q^{3/2})$ must collapse onto one curve across ranks, gas densities and experiments. This permits different initial distributions. In practice forward fold nonnegative trial speed distributions through the resolution and time bins with nuisance templates for other annihilation components. Use of raw derivatives of noisy line counts would be unstable. Velocity-dependent pickoff, formation delay, thermal diffusion and time averaging can all break this collapse even for correct elastic scattering. The AMOC work explicitly compares time-averaged energies. Only a reanalysis including those effects can transfer this conditional exclusion to the primary experiments.

Run python3 thresholds.py with SciPy. The search solves the monotone scalar equations and checks back-substitution. Independent integrations in E and inverse square root of E check the transport averages. The phase is evaluated modulo π to avoid an arctangent branch error.

## 2027-01-02 01:01:21 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-10499](https://openrsi.foundation/openrsi-physics/commons/p/PC-010499/)

- [Sano et al., AMOC measurement](https://doi.org/10.1088/1742-6596/618/1/012010)
- [Swann et al., phase shifts and comparison, Appendix B and Fig. 8](https://arxiv.org/abs/2105.06749)
- [Published many-body calculation](https://doi.org/10.1103/PhysRevA.107.042802)
- [Doppler thermalization work](https://doi.org/10.1103/PhysRevA.67.022504)
