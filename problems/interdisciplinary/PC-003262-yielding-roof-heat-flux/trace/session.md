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
