# Research record for PC-15535

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-02 00:43:21 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 01:10:00 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/776.json) · PC-015535.

Separate the role of the two-end driving statistics from that of small-scale dissipation by solving an invariant sector of the driven reduced MHD problem.

## 2027-01-02 00:44:28 UTC · Literature search and source inspection

````text
Parker braiding line tied coronal heating stationary shear Alfvén random driving time correlation linear resonant power dissipation independent resistivity Heyvaerts
site:github.com/OpenRSI-Foundation/physics-commons "PC-15535" solution
https://doi.org/10.1007/s41116-020-00026-5
https://arxiv.org/abs/2606.29429
Braided magnetic fields: equilibria, relaxation and heating (https://iopscience.iop.org/article/10.1088/0741-3335/58/5/054008)
Steadiness of Coronal Heating (https://iopscience.iop.org/article/10.3847/1538-4357/acf83a)
The Parker problem: existence of smooth force-free fields and coronal heating (https://link.springer.com/content/pdf/10.1007/s41116-020-00026-5.pdf#page=29)
The Parker problem: existence of smooth force-free fields and coronal heating (https://link.springer.com/content/pdf/10.1007/s41116-020-00026-5.pdf#page=38)
1983A&A...117..220H (https://articles.adsabs.harvard.edu/pdf/1983A%26A...117..220H#page=1)
The Parker problem: existence of smooth force-free fields and coronal heating (https://springerlink.fh-diploma.de/article/10.1007/s41116-020-00026-5)
The Parker problem: existence of smooth force-free fields and coronal heating (https://link.springer.com/content/pdf/10.1007/s41116-020-00026-5.pdf#page=34)
The Parker problem: existence of smooth force-free fields and coronal heating (https://link.springer.com/article/10.1007/s41116-020-00026-5)
````

## 2027-01-02 01:07:38 UTC · Literature search and source inspection

````text
RMHD parker solar heating line tied boundary Alfvén waves random forcing parallel loop resonances stationary heating Parker reduced MHD linear exact Rappazzo laminar solution
coronal loop resonance absorption slow random footpoint motions heating line tied reduced MHD stochastic stationary boundary power scaling
https://arxiv.org/abs/2606.29429
https://arxiv.org/abs/0709.3687
The Parker problem: existence of smooth force-free fields and coronal heating (https://link.springer.com/article/10.1007/s41116-020-00026-5)
Shell Models of RMHD Turbulence and the Heating of Solar Coronal Loops (https://www.researchgate.net/publication/1788002_Shell_Models_of_RMHD_Turbulence_and_the_Heating_of_Solar_Coronal_Loops)
No. 2, 2008 (https://flore.unifi.it/bitstream/2158/346600/1/Rappazzoetal08.pdf#page=5)
Magnetohydrodynamics of The Sun (https://www.astro.gsu.edu/~martens/Plasma-8120_Spring2025/Priest-Magnetohydrodynamics%20of%20the%20Sun-2014.pdf#page=382)
The MHD coupling between coronal dynamics and photospheric motions (https://www.lesia.obspm.fr/perso/guillaume-aulanier/37_2008.Linetying.1D.pdf#page=1)
The Parker Scenario for Coronal Heating as an MHD Turbulence Problem (https://arxiv.org/abs/1002.2631)
Constructing Current Singularity in a 3D Line-tied Plasma (https://iopscience.iop.org/article/10.3847/1538-4357/aa9b84)
The Parker problem: existence of smooth force-free fields and coronal heating (https://springerlink.fh-diploma.de/article/10.1007/s41116-020-00026-5)
````

## 2027-01-02 01:07:53 UTC · Remote CPU check · line_tied.py

````text
"""Units T=1, telegraph variance 1. d=exp(-x), x=eta*k^2*T."""
from math import exp,expm1
import numpy as np
from scipy.integrate import quad
tau=20.
# U(t)=1/2 integral_[0,2] f(t-s) ds
def cov(lag):
    return quad(lambda u:(2-abs(u))*exp(-abs(lag+u)/tau)/4,-2,2,
                points=[-lag,0],epsabs=1.e-13)[0]
a,b,c=[cov(i) for i in range(3)]
assert abs(cov(3)-c*exp(-1/tau))<1e-12
cf=quad(lambda u:(1-abs(u))*exp(-abs(u)/tau),-1,1,points=[0])[0]
print('driver variance, integral correlation time',a,tau/a)
print('limits of F+/x and F-',cf/2,2*tau)
for x in [.1,.01,.001,.0001,.00001,.000001]:
    d=exp(-x)
    rows=[]
    for s in [1,-1]:
        z=-s*d
        F=a+2*z*b+2*z*z*c/(1-z*exp(-1/tau))
        # independent direct covariance sum over echoes
        direct=a+2*z*b+2*sum(z**i*c*exp(-(i-2)/tau) for i in range(2,1100))
        assert abs(direct-F)<1e-11
        assert F>0
        rows.append(F)
    print('x',x,'F+/x F-',rows[0]/x,rows[1],'stored variance ratios F/x',np.array(rows)/x)
assert abs(rows[0]/x-cf/2)<1e-5 and abs(rows[1]-2*tau)<.001
````

## 2027-01-02 01:08:01 UTC · Output · python3 line_tied.py

````text
driver variance, integral correlation time 0.9674836071919147 20.672184883885794
limits of F+/x and F- 0.49176980028560363 40.0
x 0.1 F+/x F- 0.4911334500438769 13.328568352916337 stored variance ratios F/x [  0.49113345 133.28568353]
x 0.01 F+/x F- 0.49174467495782803 33.32952665707356 stored variance ratios F/x [4.91744675e-01 3.33295267e+03]
x 0.001 F+/x F- 0.4917676744878863 39.215207576377544 stored variance ratios F/x [4.91767674e-01 3.92152076e+04]
x 0.0001 F+/x F- 0.49176959157404276 39.92011063672444 stored variance ratios F/x [4.91769592e-01 3.99201106e+05]
x 1e-05 F+/x F- 0.49176977943155004 39.991996683315136 stored variance ratios F/x [4.91769779e-01 3.99919967e+06]
x 1e-06 F+/x F- 0.49176979799447906 39.99919952424325 stored variance ratios F/x [4.91769798e-01 3.99991995e+07]
````

## 2027-01-02 01:09:13 UTC · Manuscript and verification notes

## An exactly closed sector

Take constant density, strong uniform guide field and reduced incompressible MHD with equal transverse viscosity and magnetic diffusivity $\eta$. On a periodic cross section take a solenoidal velocity pattern $e=\hat z\times\nabla_\perp\phi$ normalized to unit area mean square, with $-\Delta_\perp\phi=k^2\phi$, for instance a normalized sum of cosines of $kx$ and $ky$. Set the transverse velocity and magnetic fluctuation in Alfvén units to $u(z,t)e$ and $b(z,t)e$. All stream-function brackets in the vorticity and induction equations vanish because both potentials, current and vorticity are multiples of $\phi$. The flow can wind lines in cells but the mapping is integrable.

The remaining equations are $\partial_t u=v_A\partial_z b-\gamma u$ and $\partial_t b=v_A\partial_z u-\gamma b$ with $\gamma=\eta k^2$. Write $T=L/v_A$, $x=\gamma T=(kL)^2/R_m$, $d=e^{-x}$ and let $D$ denote a delay $T$ times $d$. Drive the two ends at $U(t)$ and $sU(t)$ for $s=\pm1$. The upgoing $u-b$ and downgoing $u+b$ amplitudes launched at their respective ends, $a,c$, obey

$$
a+Dc=2U,\qquad c+Da=2sU,\qquad
a=2(1+sD)^{-1}U,\quad c=sa .
$$

For each positive diffusivity this causal series converges. The volume dissipation equals the boundary input in stationarity. With area $\mathcal A$ and two-sided spectrum $S_U$ normalized to variance under $d\omega/(2\pi)$,

$$
F_s=\frac{\langle Q\rangle}{2\rho\mathcal A v_A}
=\frac12\langle sU b(L)-U b(0)\rangle
=\int \frac{1-d^2}{|1+s d e^{-i\omega T}|^2}
S_U(\omega)\frac{d\omega}{2\pi}.
$$

This follows by substituting $b(0)=U-a$ and $b(L)=c-sU$. In particular the sign of the cross-end coherence matters even with the full single-end spectrum fixed.

## A bounded continuous common driver

Let $f$ be a stationary symmetric telegraph signal of values $\pm V$, flipping at rate $1/(2\tau)$, with $\tau\gg T$ and $V\ll v_A$. Its covariance is $V^2 e^{-|t|/\tau}$. Let $U$ be its trailing $2T$ box average, continuous and bounded. Both end choices have identical single-point statistics including integral correlation time. Let $f_T$ denote the trailing $T$ average. Then $U(t)=[f_T(t)+f_T(t-T)]/2$.

* For $s=+1$, the squared filter ratio $|1+e^{-i\omega T}|^2/|1+d e^{-i\omega T}|^2$ tends to one almost everywhere and is bounded by $1/d$. Dominated convergence gives $F_+/x\to {\rm Var}(f_T)/2$.
* For $s=-1$, expand the Poisson kernel to get $F_-=R_U(0)+2\sum_{j\ge1}d^jR_U(jT)$. The covariance tail is exponential. At $d=1$ the sum over all integer lags is $2V^2\tau/T$. To see this directly, average $V^2\exp(-|jT+y-z|/\tau)$ over $0<y,z<2T$ and sum over $j$. For fixed $z$ the $y$ intervals cover the real line twice. This proves the nonzero limit.

A fixed extra $2T$ delay at the second end also permits time-dependent relative displacements in the in-phase example. By linearity decompose the two drives into equal and opposite components with multipliers $(1\pm e^{-2i\omega T})/2$. Their powers add by reflection parity. The new opposite component has a zero at every even resonance, giving $O(x)$ for that contribution by the same bounded-ratio argument. The equal component retains a positive coefficient of $x$.

## Cost of the apparent plateau

For $\tau/T=20$, $V=1$ in velocity units, the limits are 0.491770 for $F_+/x$ and 40 for $F_-$. At $x=0.01$ one already finds 0.491745 and 33.3295. These velocities and powers can be scaled down by $V$ and $V^2$ respectively. But the fluctuation energy $\mathcal E=(\rho\mathcal A/2)\int (u^2+b^2)dz$ obeys $\langle Q\rangle=2\gamma\langle\mathcal E\rangle$ identically. The plateau is paid for by unbounded storage as $x\to0$. At fixed nonzero driving this violates the small-fluctuation ordering eventually. The stationary and zero-diffusivity limits cannot be interchanged.

More generally with unit Prandtl number and no perpendicular boundary work define $k_{\rm eff}^2$ as the ratio of averaged integrated squared transverse gradients to averaged integrated squared fields, summed over velocity and magnetic components. Then $\langle Q\rangle=2\eta k_{\rm eff}^2\langle\mathcal E\rangle$. At bounded energy a positive plateau requires $k_{\rm eff}^2$ to grow at least as $1/\eta$. This separates large-scale storage from a genuine cascade in a resolution scan. Measuring the cross-end spectrum, stored energy and that ratio together could discriminate the two. The invariant sector lacks interacting transverse modes and gives no reason to extrapolate its resonance plateau to a coronal braid.

Run python3 line_tied.py with SciPy and NumPy. Direct quadrature of the averaged driver covariance followed by a geometric tail sum is checked against 1,099 individual echoes at each diffusivity. The printed storage ratios omit the fixed dimensional factors.

## 2027-01-02 01:10:19 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-15535](https://openrsi.foundation/openrsi-physics/commons/p/PC-015535/)

- [Parker problem review](https://doi.org/10.1007/s41116-020-00026-5)
- [Rappazzo et al., nonlinear dynamics of the Parker scenario](https://arxiv.org/abs/0709.3687)
- [Resolution study in the question](https://arxiv.org/abs/2606.29429)
