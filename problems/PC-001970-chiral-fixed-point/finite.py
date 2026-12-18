"""PC-1970. Cross-check in unrescaled, finite-rank couplings.
All input coupling squares or quartics are in units of 16 pi^2.
The first four betas include the exact colour and multiplicity factors.
The scalar terms include both portal back reactions.
"""
import numpy as np
from scipy.optimize import root
from scipy.integrate import solve_ivp

def check(k):
    N=2*k*(11*k-12)
    M=4*k*k
    n=(11*k+2)*(11*k-12)-M
    if (n+M)*2*k!=(11*k+2)*N or 2*k*N!=(11*k-12)*M:
        raise ArithmeticError
    CN=(N*N-1)/(2*N)
    CM=(M*M-1)/(2*M)
    TN=TM=.5
    def beta(t,q):
        # q = k times the rescaled variables of the note
        A,B,Y,W,U,V,Z,P=q/k
        a,b,y,h,u,v,z,p=A/N,B/M,Y/N,W/N,U/n,V/n**2,Z/N,P/(n*N**.5)
        # Gauge contributions of each Weyl multiplet (multiplicity,dN,dM)
        fn=fm=sn=sm=cn=cm=0
        for copies,i,j in [(1,N,M),(M,N,1),(N,1,M),(n,N,1),(n,N,1)]:
            ti=TN*copies*j if i>1 else 0
            tj=TM*copies*i if j>1 else 0
            fn+=ti
            fm+=tj
            sn+=ti*(2*CN+10*N/3)
            sm+=tj*(2*CM+10*M/3)
            cn+=2*ti*CM if j>1 else 0
            cm+=2*tj*CN if i>1 else 0
        # Avoid loss of precision in the leading beta coefficient
        dN=(2*fn-11*N)/3+TN/3
        dM=(2*fm-11*M)/3
        g1=dN+(-34*N*N/3+sn+(4*CN+2*N/3)*TN)*a+cn*b-n*n*y-M*h/2
        g2=dM+(-34*M*M/3+sm)*b+cm*a-N*h
        f1=y*(N+n)-6*CN*a
        f2=h*(M+(N+1)/2)-3*CN*a-6*CM*b
        du=8*n*u*u+24*u*v+4*N*y*u-2*N*y*y
        dv=(4*n*n+16)*v*v+16*n*u*v+12*u*u+4*N*y*v+N*p*p
        dz=4*(N+4)*z*z+4*M*h*z-2*M*h*h-12*CN*a*z+(3*N/4+.75-3/N+1.5/N**2)*a*a+n*n*p*p
        dp=p*(2*N*y+2*M*h-6*CN*a+4*(N+1)*z+4*(n*n+1)*v+8*n*u+4*p)
        return k*np.array([2*a*a*N*g1,2*b*b*M*g2,2*y*N*f1,2*h*N*f2,n*du,n*n*dv,N*dz,n*N**.5*dp])
    sol=root(lambda q:beta(0,q)*[k*k,k*k,k,k,k,k,k,k],
             [.73,.16,.35,2.31,.32,-.22,1.05,0],tol=1e-12)
    v=sol.x
    err=max(abs(beta(0,v)*[k*k,k*k,k,k,k,k,k,k]))
    if err>1e-10 or min(v[[0,1,2,3,4,6]])<=0 or v[4]+v[5]<=0 or abs(v[-1])>1e-9:raise ArithmeticError(sol)
    # Complex-step derivative. Columns map real coupling perturbations.
    J=np.stack([beta(0,v+1.e-24j*row).imag*1.e24 for row in np.eye(8)],axis=1)
    ev,vec=np.linalg.eig(J)
    if np.sum(ev.real<0)!=1 or np.any(ev.real==0):raise ArithmeticError(ev)
    idx=ev.real.argmin()
    w=vec[:,idx].real/vec[0,idx].real
    print("k",k,"N,M,n",N,M,n,"max scaled residual %.3g"%err)
    print(" k times scaled root",*(round(t,8) for t in v))
    print(" slow eigenvalues x k^2",*(round(t.real*k*k,7) for t in sorted(ev,key=abs)[:2]))
    if k==100:
        # Depart from the fixed point toward the IR over a short interval.
        # Backward integration damps irrelevant numerical contamination.
        x=v-1.e-4*w
        flow=solve_ivp(beta,(0,-1/abs(ev[idx].real)),x,method="DOP853",rtol=1.e-11,atol=1.e-13)
        if not flow.success:raise ArithmeticError
        ratios=abs((flow.y[:2,-1]-v[:2])/(x[:2]-v[:2]))
        if np.any(abs(ratios-np.e)>.01):raise ArithmeticError(ratios)
        print(" IR departure factors A,B",*ratios)
for k in (30,100,300,1000,3000):check(k)
