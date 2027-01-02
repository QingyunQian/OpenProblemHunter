# Revision log · PC-3262

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision · 2027-01-02 02:29:10 UTC

[Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/19237#issuecomment-8295962490)

I reproduced the velocity-truncation failure on the old 18 cases. In particular the trial load at H=1, Ra=4500 and Y=140 falls to 106.66 and 103.72 when the basis is enlarged, so I withdraw the yield claim and the old accuracy interpretation. I replaced the ansatz by 2D variable-viscosity Stokes convection with a local stress-limited cold component. The revised closure uses 27 calibration points and eight withheld cases at Ra=25,000–100,000. Four mesh levels and two coarser-grid stability checks are archived. Peak withheld surface and basal flux errors are 6.51% and 8.03%, respectively, for the steady branch only.

Use Python 3, NumPy and SciPy with one BLAS thread. For the quick check use only the last command on the archived tables. The first command uses mantle.py solely to recover the superseded drag and reproduces the 18 velocity-enrichment comparisons. The next two independently generate 140 resolved steady runs and 70 linear stability diagnostics, respectively. Floating point output, particularly residuals, can differ in the last digits across libraries.

Run from this directory.

```sh
python3 enrichment.py > enrichment.txt
python3 convection.py > grid.txt
python3 stability.py > stability.txt
python3 closure.py grid.txt
```

## Current revision and evidence

## Retraction and direct check of the old truncation

The earlier 1.67% comparison changed thermal resolution while fixing two velocity amplitudes. I withdraw it as an accuracy claim for resolved convection, and withdraw the inferred yield transition at $Ra=4500,\ H=1,\ Y=140$.

For a direct sensitivity test keep the old thermal basis through $(10,16)$ and the original thin-sheet drag coefficient $D_{\rm old}$ fixed. Enrich the velocity by adding all harmonics $1\le n\le N_v$, $1\le m\le M_v$ with streamfunction $\sin(n\pi x)\sin(m\pi z)/\pi$. Their diagonal viscous coefficients are $\pi^2(n^2+m^2)^2/4$. Couple the old generalized stress only to the first surface harmonic, $v_{nm}=\mathbf1_{n=1}(-1)^{m+1}m$. Given the unrestricted buoyancy-driven coefficients $B$ and diagonal stiffness $K$, the clipped stress is
$$
R=\mathrm{clip}\left(\frac{D_{\rm old}v^TB}{1+D_{\rm old}v^TK^{-1}v},-Y,Y\right),\quad
g=B-K^{-1}vR.
$$
The program solves for thermal coefficients at each velocity iterate with the projected advection operator, then imposes this momentum relation. In the headline case the trial load $D_{\rm old} v^Tg$ is 686.16, 106.66 and 103.72 at $(1,2)$, $(4,8)$ and $(6,12)$ respectively. The two enriched solves do **not** yield. Even at $Y=400$ the transported heat changes from 0.857 to 1.446. At $Ra=2300,H=1,Y=400$ the old two-mode value 0.279 is about 66% below the enriched 0.812. All 18 comparisons are archived. This is a sensitivity test, not evidence that the last spectral cutoff has converged. The new constitutive model and strength units below are separate from that test.

## Replacement mantle model

Consider a unit square of depth and width $d$ with the side walls as reflection planes for a period-two roll. The temperature drop $\Delta T>0$ is imposed, with $T=1$ below, $T=0$ above and insulating sides. All boundaries are impermeable and tangentially stress-free. In units of $d$, $d^2/\kappa$, $\Delta T$ and $\eta_b\kappa/d^2$, use
$$
-\nabla p+\nabla\cdot(2\mu D)+Ra\,T\hat z=0,\qquad \nabla\cdot{\bf u}=0,\qquad
T_t+{\bf u}\cdot\nabla T=\nabla^2T+H ,
$$
where $D=(\nabla{\bf u}+\nabla{\bf u}^T)/2$, $Ra=\rho g\alpha\Delta T d^3/(\eta_b\kappa)$, and $H=Q d^2/(k_T\Delta T)$ for volume heating $Q$ and thermal conductivity $k_T$. Use a smooth regularization of a yielding cold component in parallel with a Newtonian background,
$$
e=(2D:D)^{1/2},\quad a=\max(100^{1-T}-1,0),\quad
\mu=1+\frac{a}{\sqrt{1+(ae/Y)^2}},\qquad
Y=\frac{\tau_y d^2}{\eta_b\kappa}.
$$
The zero-rate viscosity contrast is 100. Under the stress invariant $\sqrt{\sigma:\sigma/2}$ the extra stress $2(\mu-1)D$ approaches the dimensional strength $\tau_y$ at large strain rate. The **total** stress retains a viscous floor, so this is regularized viscoplasticity. The scalar stress derivative at fixed $T$ is $1+a[1+(ae/Y)^2]^{-3/2}>0$. There is no prescribed drag at the top and no basis-dependent strength. Strength acts most strongly in the cold high-viscosity lid. For a reproducible diagnostic call a cell softened if $ae>Y$, which corresponds to at least a $1-1/\sqrt2$ fractional reduction of the excess viscosity. This is a crossover, not a sharp yield surface.

## Flux closure

Normalize upward fluxes by $k_T\Delta T/d$ at **both** boundaries. Let $q=\langle wT\rangle$ denote volume-averaged advective transport on a steady branch. Horizontal averaging gives $d\langle wT-T_z\rangle_x/dz=H$ and integrating over depth gives $1+q$. Testing Stokes with the velocity gives $Ra\,q=\langle\mu e^2\rangle$. Hence
$$
Nu_s=1+H/2+q,\qquad Nu_b=1-H/2+q.
$$
These identities would also hold for a stationary time average. For the solutions below the steady value is itself the time average.

The following table closes the unknown $q$ without solving the PDE online. Entries are from the $N=96$ calculations at the 27 calibration nodes.

| $Ra$ | $H$ | $Y=1500$ | $6000$ | $24000$ |
|---:|---:|---:|---:|---:|
| 25000 | 0 | 2.585858 | 1.322019 | 1.256817 |
| 25000 | .5 | 2.652721 | 1.310978 | 1.247661 |
| 25000 | 1 | 2.718667 | 1.285668 | 1.224418 |
| 50000 | 0 | 4.239021 | 2.508963 | 2.040774 |
| 50000 | .5 | 4.316446 | 2.495491 | 1.993615 |
| 50000 | 1 | 4.392620 | 2.467098 | 1.935707 |
| 100000 | 0 | 6.265261 | 4.425508 | 2.998047 |
| 100000 | .5 | 6.311724 | 4.508392 | 2.940115 |
| 100000 | 1 | 6.353404 | 4.583154 | 2.867487 |

Use the coordinates $(\log_2 Ra,H,\log_2 Y)$ and locate the containing cell. With normalized local coordinates $t_i\in[0,1]$ and corner indices $\epsilon_i\in\{0,1\}$, set
$$
\widehat q=\exp\left[\sum_{\epsilon}\log(q_\epsilon)\prod_{i=1}^3
\big((1-\epsilon_i)(1-t_i)+\epsilon_i t_i\big)\right].
$$
Insert this single positive value into both fluxes. The construction preserves the exact heat budget, including away from table points. At fixed $H,Y$ it is a local power law in $Ra$, with exponents varying by cell. Do not extrapolate. To recover dimensional heat flux multiply by $k_T\Delta T/d$, updating the inputs when temperatures or reference viscosity change within the specified model.

## Resolved velocity and temperature

Write $(u,w)=(-\psi_z,\psi_x)$ with zero streamfunction at the boundary. The weak equation tested with a streamfunction $\varphi$ is
$$
\int\mu[4\psi_{xz}\varphi_{xz}
+(\psi_{xx}-\psi_{zz})(\varphi_{xx}-\varphi_{zz})]
=Ra\int T\varphi_x .
$$
There is no projection onto just two velocity profiles. With $N$ cells in each direction, the unknowns are $(N-1)^2$ internal streamfunction values and $(N-1)(N+1)$ free temperatures. Elimination of pressure enforces incompressibility. In each cell evaluate $2\psi_{xz}$ by the four-corner cross difference times $2/h^2$, $h=1/N$. Evaluate $G=\psi_{xx}-\psi_{zz}$ by centered differences at internal vertices and put $G=0$ on the walls for free slip. Use the square of the first quantity plus the mean of the four $G^2$ values as $e^2$, and cell mean $T$ in the viscosity. The weak stress uses the same averages with products of trial and test derivatives. This gives a positive discrete dissipation.

For heat, use vertex control volumes with half widths at the walls. Compute volume transports across their faces by differencing cell-center streamfunctions (means of four corners) with the appropriate signs, using zero at the physical walls. The fluxes telescope to zero divergence. Center the face temperature, use ordinary centered diffusive fluxes, and form the Stokes buoyancy term with the adjoint of exactly the vertical transport pairing used in $q$. The wall temperature equations are withheld and their reactions give the two boundary fluxes independently of the reconstruction. The largest internal residual in the three checks $Nu_s-Nu_b=H$, $Nu_s=1+H/2+q$, and dissipation divided by $Ra$ equal to $q$ was $1.91\times10^{-12}$ before rounding the output.

The solver uses a coupled damped Newton iteration with the viscosity tangent. Start at $Ra=2200$ on an isoviscous single roll, continue in $Ra$ and log contrast to $Ra=15000$, then increase the drive, reduce strength and raise the heating. Prolong each case by cubic interpolation and re-solve on each finer grid. The seed selects a branch. It does not fix the converged velocity field.

## Range, precision and stability checks

Use 35 parameter triples on each of $N=24,48,72,96$. These are 27 table points and eight withheld cell centers at $Ra=25000\sqrt{2}$ or $50000\sqrt{2}$, $H=0.25$ or 0.75, and $Y=3000$ or 12000. None of the eight center values enter the interpolation table. Absolute relative discrepancies use the finer simulation as denominator.

| Grid vs 96 | Max $q$ | Max $Nu_s$ | Max $Nu_b$ | Max absolute mobility difference |
|---:|---:|---:|---:|---:|
| 24 | 3.435% | 2.962% | 3.154% | .00919 |
| 48 | .661% | .570% | .609% | .00176 |
| 72 | .171% | .147% | .157% | .00046 |

The largest held-out relative errors are 9.981% in $q$, 6.507% in $Nu_s$ and 8.032% in $Nu_b$. The worst case is $Ra\approx70711,H=.75,Y=12000$ where $\widehat q=2.83211$ versus $q=2.57509$. At $Y=3000$ with that same heating and drive the error is in the opposite direction, 4.19944 versus 4.46122. Rebuilding the table on $N=72$ against the same $N=96$ tests gives maxima 9.911%, 6.461% and 7.976%. Interpolation is the larger observed error. These extrema are empirical checks at the specified sites, not uniform error bounds or a continuum extrapolation.

Define mobility as rms tangential surface speed divided by volume rms speed. Use a second-order one-sided surface derivative and control-volume-weighted face speeds in the interior. Mobility need not be bounded by one. At $Ra=10^5,H=1$ the strength dependence is

| $Y$ | $Nu_s$ | $Nu_b$ | Mobility | Softened area fraction |
|---:|---:|---:|---:|---:|
| 24000 | 4.36749 | 3.36749 | .38260 | 0 |
| 6000 | 6.08315 | 5.08315 | .82434 | .06695 |
| 1500 | 7.85340 | 6.85340 | 1.04261 | .46050 |

Thus the sweep reaches a sluggish cold lid, partial softening with higher mobility, and a nearly mobile end. The intermediate point has a large transport change even though a small area crosses the softening threshold. Smooth weakening already acts outside that area. At the two stronger settings a single strength-independent scaling would give the same fluxes for both.

For an additional local stability check let $J$ be the coupled residual Jacobian with indices $s$ for streamfunction and $t$ for temperature. Eliminate the instantaneous Stokes perturbation and diagonalize
$$
-M_t^{-1}(J_{tt}-J_{ts}J_{ss}^{-1}J_{st})
$$
with the diagonal thermal control volumes $M_t$. On all 35 cases, the largest real part lies between −18.084 and −11.600 for $N=24$ and between −18.496 and −11.665 for $N=48$, in inverse diffusion-time units. This additional calculation uses the two coarser grids only. It probes infinitesimal perturbations in the same box and boundary conditions, without establishing nonlinear or long-wavelength stability.

The closure is for this steady plane branch, aspect ratio, viscosity contrast and regularization. The tests do not establish branch uniqueness or applicability to unrestricted time-dependent convection, stagnant episodes, magmatic heat transfer, spherical shells or planetary Rayleigh numbers. Those are major remaining parts of the cooling problem.

```text
N 24 max relative difference from N=96 in q, top, bottom 3.435% 2.962% 3.154% max abs mobility diff 0.00919
N 48 max relative difference from N=96 in q, top, bottom 0.661% 0.570% 0.609% max abs mobility diff 0.00176
N 72 max relative difference from N=96 in q, top, bottom 0.171% 0.147% 0.157% max abs mobility diff 0.00046
N 96 max relative difference from N=96 in q, top, bottom 0.000% 0.000% 0.000% max abs mobility diff 0.00000
max internal balance residual 1.91e-12
temperature range 0.0 1.0
mobility range 0.30679 1.0438
softened fraction range 0 0.58355
q at N=96, strengths increase across columns
 25000 0.0 2.585858 1.322019 1.256817
 25000 0.5 2.652721 1.310978 1.247661
 25000 1.0 2.718667 1.285668 1.224418
 50000 0.0 4.239021 2.508963 2.040774
 50000 0.5 4.316446 2.495491 1.993615
 50000 1.0 4.392620 2.467098 1.935707
100000 0.0 6.265261 4.425508 2.998047
100000 0.5 6.311724 4.508392 2.940115
100000 1.0 6.353404 4.583154 2.867487
held-out Ra H Y     q_sim q_pred  relative errors in q, top, bottom
35355.339 0.25 3000 2.58349 2.46474 -4.596% -3.202% -3.434%
35355.339 0.25 12000 1.65645 1.69838 +2.532% +1.508% +1.657%
35355.339 0.75 3000 2.62702 2.47740 -5.696% -3.739% -4.601%
35355.339 0.75 12000 1.61658 1.67233 +3.449% +1.864% +2.487%
70710.678 0.25 3000 4.37174 4.16403 -4.751% -3.779% -3.959%
70710.678 0.25 12000 2.62953 2.86028 +8.776% +6.146% +6.585%
70710.678 0.75 3000 4.46122 4.19944 -5.868% -4.485% -5.147%
70710.678 0.75 12000 2.57509 2.83211 +9.981% +6.507% +8.032%
max held-out errors (%) 9.981 6.507 8.032
max held-out errors (%) using N=72 training against N=96 9.911 6.461 7.976
Ra 100000 H 0 Y 24000  top 3.998047 bottom 3.998047 mobility 0.406932 softened 0.000000
Ra 100000 H 1 Y 6000  top 6.083154 bottom 5.083154 mobility 0.824336 softened 0.066949
Ra 100000 H 1 Y 1500  top 7.853404 bottom 6.853404 mobility 1.042607 softened 0.460503
N 24 growth range -18.083381 -11.601032, stable 35/35, max stationary residual 1.078e-08
N 48 growth range -18.495562 -11.665546, stable 35/35, max stationary residual 2.994e-08
```

## Sources

[Official statement for PC-3262](https://openrsi.foundation/openrsi-physics/commons/p/PC-003262/)

- [Cooling models and the intermediate-lid gap](https://arxiv.org/pdf/2603.25232)

## Historical record before review

The following is the original submission record, retained for audit. The revision above supersedes it.

# Research record for PC-3262

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-01 23:39:43 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:53:29 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/175635c62ff46bda0aaba8eec43789d0d0941b5d/data/commons/p/163.json) · PC-003262.

Surface and basal heat flux as functions of Rayleigh number, volumetric heating and yield strength in a tractable viscoplastic lid model. I compare steady sluggish and partially yielded rolls over 18 parameter combinations.

## 2027-01-02 00:04:11 UTC · Literature search and source inspection

````text
intermediate lid regimes thermal heat transport scaling mantle transitions Nusselt 2026
site:github.com/OpenRSI-Foundation/physics-commons "PC-3262" solution
https://arxiv.org/abs/2603.25232
Scaling laws of convection for cooling planets in a stagnant lid regime (https://www.sciencedirect.com/science/article/pii/S0031920118301936)
Prépar (https://theses.md.univ-paris-diderot.fr/THIRIET_Melanie_2_complete20181022.pdf#page=66)
The efficiency of plate tectonics and nonequilibrium dynamical evolution of planetary mantles (https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2015GL065621)
Geophysical Journal International (https://watermark02.silverchair.com/ggu275.pdf?token=AQECAHi208BE49Ooan9kkhW_Ercy7Dm3ZL_9Cf3qfKAc485ysgAAA0swggNHBgkqhkiG9w0BBwagggM4MIIDNAIBADCCAy0GCSqGSIb3DQEHATAe
Geophys. J. Int. (2020) 220, 18–36 (https://watermark02.silverchair.com/ggz417.pdf?token=AQECAHi208BE49Ooan9kkhW_Ercy7Dm3ZL_9Cf3qfKAc485ysgAAA0kwggNFBgkqhkiG9w0BBwagggM2MIIDMgIBADCCAysGCSqGSIb3DQEHATA
Core and mantle thermal evolution constraints on the onset of plate tectonics and a long-lived geodynamo (https://arxiv.cnoctave.top/pdf/2603.25232#page=18)
1107.PDF (https://www.hou.usra.edu/meetings/lpsc2020/eposter/1107.pdf#page=1)
1107.PDF (https://www.hou.usra.edu/meetings/lpsc2020/pdf/1107.pdf#page=2)
````

## 2027-01-02 00:32:53 UTC · Inspect source

````text
https://arxiv.org/pdf/2603.25232 (intermediate, squishy, Rayleigh, Nusselt)
````

## 2027-01-02 00:40:51 UTC · Remote CPU check · mantle.py

````text
"""Steady convection with a yielding roof, plus thermal linear stability."""
import numpy as np
from scipy.optimize import root
from numpy.linalg import solve,eigvals
pi=np.pi
K=pi*pi/4*np.array([4.,25.])
v=np.array([1.,-2.])
c=v@(v/K)
drag=9/c
def operators(N,M,H):
    # Integrate products with tensor Gauss-Legendre on [0,1]^2, reflecting in x.
    x,w=np.polynomial.legendre.leggauss(3*max(N,M)+10)
    X,Z=[t.ravel()[:,None]*(pi/2)+pi/2 for t in np.meshgrid(x,x)]
    weights=(np.outer(w,w)/4).ravel()
    i,j=[t.ravel() for t in np.meshgrid(np.arange(N+1),np.arange(1,M+1))]
    norm=np.where(i==0,np.sqrt(2.),2.)
    f=norm*np.cos(X*i)*np.sin(Z*j)
    dx=-pi*i*norm*np.sin(X*i)*np.sin(Z*j)
    dz=pi*j*norm*np.cos(X*i)*np.cos(Z*j)
    q=f.T*weights
    L=np.diag(pi*pi*(i*i+j*j))
    A=[];b=[];F=[]
    for m in [1,2]:
        wz=np.cos(X)*np.sin(m*Z)
        ux=-m*np.sin(X)*np.cos(m*Z)
        A.append(q@(wz*dz+ux*dx))
        b.append((q@(wz*(1+H*(Z/pi-.5)))).ravel())
        F.append((q@wz).ravel())
    A=np.array(A);F=np.array(F)
    assert np.max(abs(A+A.transpose(0,2,1)))<1.e-8
    return L,A,np.array(b),F
def branch(op,Ra,Y,guess):
    L,A,b,F=op
    def flux(g,detail=False):
        Q=L+g[0]*A[0]+g[1]*A[1]
        t=solve(Q,g@b)
        B=Ra*F@t/K
        U0=v@B
        y=drag/(1+c*drag)
        R=np.clip(y*U0,-Y,Y)
        if not detail:return B-R*v/K-g
        deriv=y if abs(y*U0)<Y else 0.
        D=np.diag(1/K)-deriv*np.outer(v/K,v/K)
        J=-Q+(b-np.array([M@t for M in A])).T@(Ra*D@F)
        return g@(F@t),v@g/np.linalg.norm(g*np.array([1.,2.])),max(eigvals(J).real),int(abs(y*U0)>Y)
    r=root(flux,guess,tol=1.e-10)
    assert np.linalg.norm(flux(r.x))<1.e-7 and r.x[0]>.1,(Ra,Y,r.x)
    return r.x,flux(r.x,True)
def main():
    for H in (0.,1.):
        models=[operators(n,m,H) for n,m in [(1,10),(6,10),(10,16)]]
        for Ra in (2300,4500,9000):
            for Y in (40,140,400):
                result=[]
                for op in models:
                    g,data=branch(op,Ra,Y,[np.sqrt(Ra/10),2])
                    result.append(data)
                (predict,*_),(mid,*_),(q,m,s,y)=result
                print('%d %4d %3d %d %.4f %.5f %.5f %+.2f%% %+.3f%% %+.3f'%(
                    H,Ra,Y,y,m,1+H/2+q,1-H/2+q,100*(predict-q)/q,100*(mid-q)/q,s))
if __name__=='__main__':main()
````

## 2027-01-02 00:41:02 UTC · Output · python3 mantle.py

````text
0 2300  40 1 0.8262 2.35994 2.35994 +5.74% -0.000% -13.826
0 2300 140 0 0.1581 1.41136 1.41136 +4.82% -0.000% -16.156
0 2300 400 0 0.1581 1.41136 1.41136 +4.82% -0.000% -16.156
0 4500  40 1 0.9192 3.38754 3.38754 +14.09% -0.001% -15.367
0 4500 140 1 0.5465 2.65317 2.65317 +20.23% -0.000% -14.979
0 4500 400 0 0.1683 2.00444 2.00444 +10.44% -0.000% -15.064
0 9000  40 1 0.9568 4.47069 4.47069 +19.86% -0.056% -16.313
0 9000 140 1 0.8170 4.09859 4.09859 +21.13% -0.022% -16.315
0 9000 400 0 0.1833 2.52310 2.52310 +18.84% -0.003% -16.101
1 2300  40 1 0.8522 2.83083 1.83083 +6.48% -0.000% -13.781
1 2300 140 0 0.1656 1.77858 0.77858 +5.85% +0.000% -11.239
1 2300 400 0 0.1656 1.77858 0.77858 +5.85% +0.000% -11.239
1 4500  40 1 0.9379 3.87441 2.87441 +14.41% -0.001% -15.358
1 4500 140 1 0.5684 3.06433 2.06433 +23.93% -0.000% -14.885
1 4500 400 0 0.1762 2.35686 1.35686 +12.00% -0.000% -14.707
1 9000  40 1 0.9706 4.96364 3.96364 +20.02% -0.056% -16.308
1 9000 140 1 0.8353 4.56089 3.56089 +21.98% -0.021% -16.291
1 9000 400 0 0.1916 2.85703 1.85703 +21.33% -0.002% -15.832
````

## 2027-01-02 00:41:17 UTC · Remote CPU check · mantle.py

````text
"""Steady convection with a yielding roof, plus thermal linear stability."""
import numpy as np
from scipy.optimize import root
from numpy.linalg import solve,eigvals
pi=np.pi
K=pi*pi/4*np.array([4.,25.])
v=np.array([1.,-2.])
c=v@(v/K)
drag=9/c
def operators(N,M,H):
    # Integrate products with tensor Gauss-Legendre on [0,1]^2, reflecting in x.
    x,w=np.polynomial.legendre.leggauss(3*max(N,M)+10)
    X,Z=[t.ravel()[:,None]*(pi/2)+pi/2 for t in np.meshgrid(x,x)]
    weights=(np.outer(w,w)/4).ravel()
    i,j=[t.ravel() for t in np.meshgrid(np.arange(N+1),np.arange(1,M+1))]
    norm=np.where(i==0,np.sqrt(2.),2.)
    f=norm*np.cos(X*i)*np.sin(Z*j)
    dx=-pi*i*norm*np.sin(X*i)*np.sin(Z*j)
    dz=pi*j*norm*np.cos(X*i)*np.cos(Z*j)
    q=f.T*weights
    L=np.diag(pi*pi*(i*i+j*j))
    A=[];b=[];F=[]
    for m in [1,2]:
        wz=np.cos(X)*np.sin(m*Z)
        ux=-m*np.sin(X)*np.cos(m*Z)
        A.append(q@(wz*dz+ux*dx))
        b.append((q@(wz*(1+H*(Z/pi-.5)))).ravel())
        F.append((q@wz).ravel())
    A=np.array(A);F=np.array(F)
    assert np.max(abs(A+A.transpose(0,2,1)))<1.e-8
    return L,A,np.array(b),F
def branch(op,Ra,Y,guess):
    L,A,b,F=op
    def flux(g,detail=False):
        Q=L+g[0]*A[0]+g[1]*A[1]
        t=solve(Q,g@b)
        B=Ra*F@t/K
        U0=v@B
        y=drag/(1+c*drag)
        R=np.clip(y*U0,-Y,Y)
        if not detail:return B-R*v/K-g
        deriv=y if abs(y*U0)<Y else 0.
        D=np.diag(1/K)-deriv*np.outer(v/K,v/K)
        J=-Q+(b-np.array([M@t for M in A])).T@(Ra*D@F)
        return g@(F@t),v@g/np.linalg.norm(g*np.array([1.,2.])),max(eigvals(J).real),int(abs(y*U0)>Y)
    r=root(flux,guess,tol=1.e-10)
    assert np.linalg.norm(flux(r.x))<1.e-7 and r.x[0]>.1,(Ra,Y,r.x)
    return r.x,flux(r.x,True)
def main():
    for H in (0.,1.):
        models=[operators(n,m,H) for n,m in [(3,6),(6,10),(10,16)]]
        for Ra in (2300,4500,9000):
            for Y in (40,140,400):
                result=[]
                for op in models:
                    g,data=branch(op,Ra,Y,[np.sqrt(Ra/10),2])
                    result.append(data)
                (predict,*_),(mid,*_),(q,m,s,y)=result
                print('%d %4d %3d %d %.4f %.5f %.5f %+.2f%% %+.3f%% %+.3f'%(
                    H,Ra,Y,y,m,1+H/2+q,1-H/2+q,100*(predict-q)/q,100*(mid-q)/q,s))
if __name__=='__main__':main()
````

## 2027-01-02 00:41:27 UTC · Output · python3 mantle.py

````text
0 2300  40 1 0.8262 2.35994 2.35994 +0.01% -0.000% -13.826
0 2300 140 0 0.1581 1.41136 1.41136 +0.00% -0.000% -16.156
0 2300 400 0 0.1581 1.41136 1.41136 +0.00% -0.000% -16.156
0 4500  40 1 0.9192 3.38754 3.38754 -0.08% -0.001% -15.367
0 4500 140 1 0.5465 2.65317 2.65317 +0.31% -0.000% -14.979
0 4500 400 0 0.1683 2.00444 2.00444 +0.13% -0.000% -15.064
0 9000  40 1 0.9568 4.47069 4.47069 -1.66% -0.056% -16.313
0 9000 140 1 0.8170 4.09859 4.09859 -0.55% -0.022% -16.315
0 9000 400 0 0.1833 2.52310 2.52310 +1.13% -0.003% -16.101
1 2300  40 1 0.8522 2.83083 1.83083 +0.01% -0.000% -13.781
1 2300 140 0 0.1656 1.77858 0.77858 +0.00% +0.000% -11.239
1 2300 400 0 0.1656 1.77858 0.77858 +0.00% +0.000% -11.239
1 4500  40 1 0.9379 3.87441 2.87441 -0.07% -0.001% -15.358
1 4500 140 1 0.5684 3.06433 2.06433 +0.32% -0.000% -14.885
1 4500 400 0 0.1762 2.35686 1.35686 +0.11% -0.000% -14.707
1 9000  40 1 0.9706 4.96364 3.96364 -1.65% -0.056% -16.308
1 9000 140 1 0.8353 4.56089 3.56089 -0.53% -0.021% -16.291
1 9000 400 0 0.1916 2.85703 1.85703 +1.08% -0.002% -15.832
````

## 2027-01-02 00:42:17 UTC · Manuscript and verification notes

## Specified mantle approximation

Use a plane layer of unit depth with a period-two roll, fixed temperatures 1 below and 0 above, unit diffusivity and interior viscosity. Use the imposed temperature difference and conductive flux as scales. Heating $H$ is volumetric. Restrict the infinite-Prandtl Stokes solve to
$$
 (u,w)=\sum_{m=1}^2 g_m(-m\cos(m\pi z)\sin(\pi x),\,\sin(m\pi z)\cos(\pi x)).
$$
These are impermeable and solenoidal. A thin upper sheet resists the surface mode $U=v^tg$, $v=(1,-2)$, with generalized stress $R=\operatorname{clip}(D U,-Y,Y)$. This is a modal viscoplastic law with nonnegative power $RU$. A sinusoidal sheet strain has amplitude proportional to $U$, with the wavelength and projection constants absorbed in $D,Y$. There is no basal drag. Using volume averages, the projected momentum equation is
$$
 K g+v R=Ra\,Ft,\quad K_{mm}=\pi^2(1+m^2)^2/4 .
$$
Here $K$ follows by integrating the squared gradients, $t$ contains temperature perturbation coefficients and $F_{mi}=\langle w_m f_i\rangle$ with $w_m$ the vertical basis function. Set $c=v^tK^{-1}v$, $D=9/c$. Then with $B=Ra K^{-1}Ft$, the exact stress is $\operatorname{clip}(D v^t B/(1+cD),-Y,Y)$ and $g=B-K^{-1}vR$. This solves the implicit rheology even on the yielded branch.

## Flux law

Subtract $T_0=1-z+Hz(1-z)/2$. Use orthonormalized $f_i\propto\cos(n\pi x)\sin(j\pi z)$, $0\le n\le N$, $1\le j\le M$. Define
$$
 L_{ii}=\pi^2(n^2+j^2),\quad
 (A_m)_{ij}=\langle f_i(u_m,w_m)\cdot\nabla f_j\rangle,\quad
 (b_m)_i=-\langle f_i w_m T_0'\rangle .
$$
The steady heat equation gives
$$
 t(g)=(L+\sum g_m A_m)^{-1}\sum g_m b_m,\quad
 Nu_s=1+H/2+g^tFt,\qquad Nu_b=1-H/2+g^tFt .
$$
Insert $t(g)$ in the momentum law and solve just two residual equations, selecting the positive convecting branch. Skew symmetry of $A_m$ ensures the inverse exists. The boundary reconstruction uses conservation: the horizontally averaged upward flux has derivative $H$ and depth average $1+\langle wT\rangle$. Thus heating contributes opposite half-offsets. At finite truncation use these conservative fluxes, not the boundary derivative of a truncated sine series.

## Range check

The proposed closure uses $(N,M)=(3,6)$. Reference calculations use $(6,10)$ and $(10,16)$ with the same momentum ansatz. At all 18 combinations in the script the two finer transported fluxes differ by under 0.06%. The small closure differs from the finest by less than 0.33% through $Ra=4500$ and less than 1.67% at 9000. At $H=1$, $Ra=4500$, the mobility diagnostic $U/\sqrt{g_1^2+4g_2^2}$ takes values 0.176, 0.568, 0.938 at $Y=400,140,40$. At 2300 the two stronger roofs coincide because neither yields. A law in $Ra$ alone would miss that change of strength sensitivity.

The equilibrium is a time-independent solution, so the time average here is exact on that branch. The code also evaluates the spectral abscissa of the linearized thermal ODE with instantaneous momentum feedback. Its Jacobian is $-(L+\sum g_mA_m)$ plus the columns $b_m-A_mt$ multiplied by the derivative of $g$ with respect to $t$, using zero derivative of clipped stress strictly beyond yield. Every finest-grid reported abscissa is negative in the retained symmetry class. These simulations cannot establish attraction from arbitrary mantle states.

Run with NumPy and SciPy. Columns are H, Ra, Y, yielded flag, signed mobility, surface and basal flux, percentage errors of the small and middle closures in the convective contribution, and largest real stability eigenvalue. Quadrature skew symmetry and momentum residuals are asserted.

## 2027-01-02 00:53:34 UTC · Prepublication check

````text
Official status open at 175635c62ff46bda0aaba8eec43789d0d0941b5d. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-3262](https://openrsi.foundation/openrsi-physics/commons/p/PC-003262/)

- [Cooling models and the intermediate-lid gap](https://arxiv.org/pdf/2603.25232)
