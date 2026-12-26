"""Finite-spin checks for the analytic susceptibility estimates. Python, SciPy."""
import numpy as np
from scipy.linalg import eigh_tridiagonal, solve_banded

def block(a,b,m,z):
    x=np.arange(max(-a,m-b),min(a,m+b)+1,dtype=float)
    y=m-x
    d=4*z*x*y
    e=2*np.sqrt((a-x[:-1])*(a+x[:-1]+1)*(b+y[:-1])*(b-y[:-1]+1))
    return x,d,e

def applyR(a,b,E,v,z):
    _,d,e=block(a,b,1,z)
    ab=np.vstack([np.r_[0,e],d-E,np.r_[e,0]])
    return v@solve_banded((1,1),ab,v)

for z in [0,1]:
    print("ZZ",z,"J, shifted energy/J, J*G11, J*Gall/N, -J^2*G12, M=1 tower gap")
    for j in [3,8,16,32,128,512]:
        n=2*j
        m,d,e=block(j,j,0,z)
        E,g=eigh_tridiagonal(d,e,select="i",select_range=(0,0))
        E=float(E[0]);g=g[:,0]
        y,d1,e1=block(j,j,1,z)
        hop=np.sqrt((j+y)*(j-y+1))
        v=hop*(g[:-1]+g[1:])
        u=np.sqrt((j-m[:-2])*(j-m[:-2]-1))*g[:-2]/n
        allR=applyR(j,j,E,v,z)
        one=allR/n**2+2*applyR(j-1,j,E,u,z)
        cross=(allR/n-one)/(n-1)
        gap=eigh_tridiagonal(d1,e1,select="i",select_range=(0,0),eigvals_only=True)[0]-E
        print(j,*(f"{t:.6f}" if abs(t)>5e-7 else "0" for t in
            [(E+4*j*(j+1))/j,j*one,j*allR/n,-j*j*cross,gap]))
        if not cross<0:raise ValueError("sign")
        if z and (abs(E+4*j*(j+1))>1e-6 or abs(gap-4)>1e-6):
            raise ValueError("Heisenberg spectrum")
