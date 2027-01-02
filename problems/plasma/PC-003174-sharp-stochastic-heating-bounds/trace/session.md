# Research record for PC-3174

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:43:21 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 01:10:00 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/158.json) · PC-003174.

Quantify when the intermittency-corrected low-beta diffusion model forces, allows or rules out a substantial share, and separate alternatives as the inertial range grows.

## 2027-01-02 00:44:22 UTC · Literature search and source inspection

````text
intermittent stochastic ion heating proton Parker Solar Probe imbalance heating law 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-3174" solution
https://arxiv.org/abs/2610.24296
Intermittent turbulence as the driver of stochastic heating in the near-Sun solar wind (https://arxiv.org/abs/2610.24296)
Stochastic Heating in the Sub-Alfvénic Solar Wind (https://arxiv.org/abs/2509.20654)
Intermittent Turbulence as the Driver of Stochastic Heating in the Near-Sun Solar Wind (https://iopscience.iop.org/article/10.3847/2041-8213/aec39c/pdf#page=8)
Parker Solar Probe: Four Years of Discoveries at Solar Cycle Minimum (https://ntrs.nasa.gov/api/citations/20230001604/downloads/s11214-023-00952-4.pdf#page=55)
Direct Measurement of Diffusion Coefficients: Evidence for Diffusive Stochastic Heating in Collisionless Plasmas (https://arxiv.org/abs/2607.11880)
Observations of cross scale energy transfer in the inner heliosphere by Parker Solar Probe (https://link.springer.com/article/10.1007/s41614-022-00097-x)
Intermittent Turbulence as the Driver of Stochastic Heating in the Near-Sun Solar Wind (https://iopscience.iop.org/article/10.3847/2041-8213/aec39c/pdf#page=1)
Perpendicular ion heating in turbulence and reconnection: magnetic moment breaking by coherent fluctuations (https://pmc.ncbi.nlm.nih.gov/articles/PMC12957655/)
````

## 2027-01-02 00:48:50 UTC · Inspect source

````text
https://arxiv.org/pdf/2610.24296 (heating rate, coefficient, helicity)
````

## 2027-01-02 00:53:44 UTC · Inspect source

````text
https://arxiv.org/pdf/2610.24296 (Maxwellian, integration, distribution function)
````

## 2027-01-02 01:01:05 UTC · Literature search and source inspection

````text
intermittent stochastic heating Mallet ion gyroradius cascade intermittency depletion 2019 heating rate model critically balanced imbalanced Chandran 2010
https://arxiv.org/abs/2509.20654
On Stochastic Heating and Its Phase-space Signatures in Low-beta Kinetic Turbulence (https://iopscience.iop.org/article/10.3847/1538-4357/abfbde)
Interplay between intermittency and dissipation in collisionless plasma turbulence (https://arxiv.org/abs/1807.09301)
6　　　　　　　　　　　　　　　　　A. Mallet and others (https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A6D9269D5A7A5CCBE810EDC8C517995B/S0022377819000357a.pdf/div-class-title-interplay-betwee
Dropouts of Fully Stripped Ions in the Solar Wind: A Diagnostic for Wave Heating versus Reconnection (https://iopscience.iop.org/article/10.3847/1538-4357/ac8976)
Perpendicular Ion Heating by Low-Frequency Alfven-Wave Turbulence in the Solar Wind (https://arxiv.org/abs/1001.2069)
"Perpendicular Ion Heating by Low-Frequency Alfvén-Wave Turbulence in t" by Benjamin D. G. Chandran, Bo Li et al. (https://digitalcommons.dartmouth.edu/facoa/2210/)
Quasi-linear theory of perpendicular ion heating by critically balanced turbulence (https://www.cambridge.org/core/journals/journal-of-plasma-physics/article/quasilinear-theory-of-perpendicular-ion-he
Interplay between intermittency and dissipation in collisionless plasma turbulence (https://www.cambridge.org/core/journals/journal-of-plasma-physics/article/interplay-between-intermittency-and-dissip
````

## 2027-01-02 01:02:01 UTC · Remote CPU check · envelopes.py

````text
"""X is gyro-scale velocity in Alfven units, fixed perpendicular-speed bin."""
from math import sqrt,exp
import numpy as np
from scipy.optimize import linprog
def bounds(beta,s,mu,c):
    m=s*s
    k=mu*m
    a=.34*sqrt(beta)
    w=(c*m-k)/(c*c-m)
    r=(w+sqrt(w*w+4*w*c))/2
    p=(m-r*r)/(c*c-r*r)
    assert abs(p*c**3+(1-p)*r**3-k)<1e-14
    def g(x):return x**3*exp(-a/x) if x>0 else 0.
    lo=exp(-a/mu)
    hi=(p*g(c)+(1-p)*g(r))/k
    # Independent discrete moment LP. Include analytic support points and random mixtures' grid.
    x=np.unique(np.r_[0.,r,mu,np.linspace(0,c,321)])
    f=np.array([g(u) for u in x])/k
    for sign,h in [(1,lo),(-1,hi)]:
        res=linprog(sign*f,A_eq=np.vstack([np.ones_like(x),x*x/m,x**3/k]),b_eq=np.ones(3))
        assert res.success and abs(sign*res.fun-h)<1e-7
    print("beta s mu cap",beta,s,mu,c,"extremal r,p",round(r,7),round(p,7),
          "activation",round(lo,7),round(hi,7),"minimum enhancement %.3g"%(mu/s*exp(a/s)*lo))
for beta in [.01,.04,.09]:
    for mu in [.012,.025,.04]:
        bounds(beta,.005,mu,.05)
for h in (0.,1/6,1/3):
    print('exponent',h,'activation vs range extension',
          [exp(-.068/.04*R**h) for R in (1.,10.,100.)])
````

## 2027-01-02 01:02:12 UTC · Output · python3 envelopes.py

````text
beta s mu cap 0.01 0.005 0.012 0.05 extremal r,p 0.004577 0.0016342 activation 0.0588165 0.3451531 minimum enhancement 127
beta s mu cap 0.01 0.005 0.025 0.05 extremal r,p 0.0036819 0.0046025 activation 0.2566608 0.4663535 minimum enhancement 1.15e+03
beta s mu cap 0.01 0.005 0.04 0.05 extremal r,p 0.0022984 0.0079036 activation 0.4274149 0.5005144 minimum enhancement 3.07e+03
beta s mu cap 0.04 0.005 0.012 0.05 extremal r,p 0.004577 0.0016342 activation 0.0034594 0.1747645 minimum enhancement 6.69e+03
beta s mu cap 0.04 0.005 0.025 0.05 extremal r,p 0.0036819 0.0046025 activation 0.0658748 0.2362587 minimum enhancement 2.66e+05
beta s mu cap 0.04 0.005 0.04 0.05 extremal r,p 0.0022984 0.0079036 activation 0.1826835 0.2535691 minimum enhancement 1.18e+06
beta s mu cap 0.09 0.005 0.012 0.05 extremal r,p 0.004577 0.0016342 activation 0.0002035 0.0885386 minimum enhancement 3.53e+05
beta s mu cap 0.09 0.005 0.025 0.05 extremal r,p 0.0036819 0.0046025 activation 0.0169075 0.1196927 minimum enhancement 6.12e+07
beta s mu cap 0.09 0.005 0.04 0.05 extremal r,p 0.0022984 0.0079036 activation 0.0780817 0.1284624 minimum enhancement 4.52e+08
exponent 0.0 activation vs range extension [0.1826835240527346, 0.1826835240527346, 0.1826835240527346]
exponent 0.16666666666666666 activation vs range extension [0.1826835240527346, 0.0824751077874705, 0.025667261440611815]
exponent 0.3333333333333333 activation vs range extension [0.1826835240527346, 0.025667261440611815, 0.00037420715738532346]
````

## 2027-01-02 01:03:16 UTC · Manuscript and verification notes

## Use the ion-scale distribution conditional on the plasma state

Bin on $\beta_\perp$, normalized cross helicity $\sigma_c=(E^+-E^-)/(E^++E^-)$, and other quantities entering the diffusion coefficient. Here $E^\pm$ are the two Elsasser energies. Use $v_t=\sqrt{2T_\perp/m_p}$ with temperature in energy units, so $v_t/v_A=\sqrt{\beta_\perp}$ for proton mass density. In a perpendicular speed bin $v$, put $X=|\delta u(v)|/v_A$, $a=c_2 v/v_A$ and

$$
g(x)=x^3e^{-a/x},\quad g(0)=0,\qquad
m=E X^2=s^2,\quad k=E X^3,\quad \mu=k/m .
$$

Expectations condition on the bin. Assume $0\le X\le C$ and $0<s<C$, so $s\le\mu\le C$. In the low-beta prescription of the PSP paper (Eqs. 4–5), the speed-dependent diffusion coefficient averaged over intermittency is $c_1 v\Omega_p v_A^3 E g(X)$. With a common monotone perpendicular distribution the differential heating is this times $-2\pi m_p\partial_v f_\perp$, in the normalization of that paper. Denote all these nonnegative factors excluding $E g$ by $W(v)$. If the distribution also fluctuates, condition on it or use weighted moments. The bound cannot be applied with a negative weight without reversing the inequality.

## Extremizers

The dimensionless activation $A=E g/k$ obeys

$$
e^{-a/\mu}\le A\le
\frac{(1-p)g(r)+pg(C)}{k},\qquad
w=\frac{Cm-k}{C^2-m},\quad
r=\frac{w+\sqrt{w^2+4Cw}}2,\quad
p=\frac{m-r^2}{C^2-r^2}.
$$

For the lower end, bias the law by $X^2/m$. Its new mean is $\mu$ and $x e^{-a/x}$ is convex with second derivative $a^2 e^{-a/x}/x^3$. Jensen gives the claim. Mass $m/\mu^2$ at $\mu$ with the rest at zero attains it. This half needs no cap.

For the upper end, a law on $r,C$ with the displayed $p$ has second moment $m$. Its third moment is $Cm-(C^2-m)r^2/(C+r)$, continuously decreasing from $Cm$ to $s^3$ as $r$ goes from zero to $s$. This proves existence and the formula. To prove maximality choose $P(x)=b_0+b_2x^2+b_3x^3$ tangent to $g$ at $r$ and matching it at $C$ (interior case). The scaled derivative $g'(x)/(2x)=(3x+a)e^{-a/x}/2$ is strictly convex for $a>0$ since its second derivative is $e^{-a/x}[(a/x)^2+a/x](a/x)/(2x)$. Thus $(P'-g')/(2x)$ is strictly concave with a zero at $r$. Its integral weighted by $2x$ from $r$ to $C$ vanishes, so its signs are negative, positive and negative with its second zero between $r$ and $C$. Consequently $P-g\ge0$ on the entire interval. Its polynomial expectation is fixed by the moments, proving the upper bound. Endpoints follow by continuity, and $a=0$ gives equality throughout.

## Decision test and range dependence

For a separately estimated positive perpendicular heating $Q_\perp$ in the same units and bin, integrate $W k$ times either bound and divide by $Q_\perp$. A lower result above 0.1 forces at least a tenth under the prescription, an upper one below 0.1 excludes it. A lower value above unity diagnoses an inconsistent energy budget. Bounds are sharp per speed, joint attainability across all speeds would require compatible scale statistics. A sample maximum is unsafe as a support bound without tail control. In its absence use $A\le1$.

For a one-speed illustration take $v=v_t$, $c_2=0.34$, $s=0.005$, $C=0.05$. At $\mu=0.012$, $\beta_\perp=0.09$ the interval is [0.000204, 0.08854] to rounding. Yet the enhancement relative to evaluating at rms is at least $(\mu/s)\exp(a/s-a/\mu)>350000$. At $\mu=0.040$ and $\beta_\perp=0.04$ the interval is [0.18268, 0.25357]. With unsuppressed bin power $W k\,\Delta v$ equal to the measured budget, these examples lie on opposite sides of a tenth. More generally if the unsuppressed ratio is $B>f>0$, then $\sqrt{\beta_\perp}\le(\mu/c_2)\log(B/f)$ suffices for share $f$ in this one-speed case. All of $B,\mu,C$ can depend on imbalance. Even exact $\sigma_c$ fixes only an energy ratio. Multiplying both Elsasser amplitudes by a common independent random factor of unit second moment preserves that ratio and their energies while changing $k$. A threshold in $\sigma_c$ alone would therefore require further closure.

For a falsifiable extension experiment let $R$ multiply outer-to-ion scale separation by increasing the outer length at fixed ion physics. Hold outer amplitudes, imbalance and beta fixed. In a constant transfer-efficiency comparison take $k=k_0/R$ and $Q_\perp=Q_0/R$, keeping $B$ fixed. Let bursts have amplitude $\mu_0 R^{-h}$ with probability $k_0 R^{3h-1}/\mu_0^3$ and zero otherwise, with $k_0\le\mu_0^3$, $0\le h\le1/3$. These laws have exactly the same third-moment scaling. The activation is $\exp[-(a/\mu_0)R^h]$. At the second example's parameters a 100-fold extension gives 0.18268, 0.02567 or 0.000374 for $h=0,1/6,1/3$ respectively. A persistent burst scale can preserve the fraction while shrinking burst amplitudes suppress it. Measure the conditional moments, spectral steepening, independent proton power and possible loss of $B$ to cyclotron transfer at each extension. No identification of third absolute moment with exact signed flux is needed for the bounds.

Run python3 envelopes.py with NumPy and SciPy. Nine moment and beta combinations are checked with linear programs on supports including both extremizers and 321 uniform grid points. Values agree within 10⁻⁷ in activation. The last three rows test the analytic scaling alternatives.

## 2027-01-02 01:10:10 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-3174](https://openrsi.foundation/openrsi-physics/commons/p/PC-003174/)

- [Intermittent turbulence as the driver of stochastic heating, equations 4–5](https://arxiv.org/abs/2610.24296)
- [Chandran et al., perpendicular heating prescription](https://arxiv.org/abs/1001.2069)
- [Mallet et al., intermittency and dissipation](https://arxiv.org/abs/1807.09301)
