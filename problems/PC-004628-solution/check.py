# SPDX-License-Identifier: Apache-2.0
"""Matched inner nonlinear monopole and outer massless tails. G is encoded in a=4 pi G."""
import numpy as np
from scipy.integrate import solve_bvp, quad

def run(a,eps,R,tol):
    def equations(t,y):
        r=eps+(R-eps)*t
        x=t/R
        w,p,H,J,M,S,I,h,q,m,s,j=y
        B=1-2*a*M/r
        dw=p/(S*B)
        dh=J/(S*B*r*r)
        d=dw**2+.5*(r*dh)**2
        v=.5*((1-w*w)/r)**2+(w*H)**2
        ratio=2*d/r
        inner=np.array([dw,S*w*((w*w-1)/r**2+H**2),dh,2*S*w*w*H,
                        B*d+v,a*ratio*S,M*S*ratio])*(R-eps)
        b=1-2*a*m*x
        o=q/(s*b)
        outer=np.array([-o,0*x,-.5*(1+o**2*b),-a*x*o**2*s,-x*o**2*s*m])/R
        return np.vstack((inner,outer))
    def bc(i,f):
        w,p,H,J,M,S,I,h,q,m,s,j=i
        return np.array([eps*p-2*S*(w-1),J/eps-S*H,M,I,h-1,s-1,
                         f[0],f[2]-f[7],f[3]-f[8],f[4]-f[9],f[5]-f[10],f[6]-f[11]])
    t=np.linspace(0,1,250)
    r=eps+(R-eps)*t
    w=r/np.sinh(r)
    h=1/np.tanh(r)-1/r
    y=np.array([w,-w*h,h,1-w*w,h*(1-w*w),np.ones_like(t),t*0,
                1-t/R,np.ones_like(t),1-t/R,np.ones_like(t),t*0])
    sol=solve_bvp(equations,bc,t,y,tol=tol,max_nodes=24000)
    assert sol.success,sol.message
    t=np.linspace(0,1,4097)
    w,p,H,J,M,S,I,h,q,m,s,j=sol.sol(t)
    B=1-2*a*M/(eps+(R-eps)*t)
    assert min(B.min(),(1-2*a*m*t/R).min(),S.min(),s.min())>.7
    mass=m[0]
    charge=q[0]
    assert abs(charge-(mass-2*a*j[0]))<4.e-7
    coeff=7*(a*mass)**2+a*(1-charge**2)
    return np.array([mass,charge,j[0],coeff])
def integrand(r):
    w=r/np.sinh(r)
    h=1/np.tanh(r)-1/r
    return h*(1-w*w)*(2*(w*h)**2/r+(1-w*w)**2/r**3)
flat=quad(integrand,0,60,epsabs=1.e-12)[0]+.5/60**2-1/(3*60**3)
for a in (0.,.03,.10):
    coarse=run(a,.0005,19,3.e-7)
    fine=run(a,.0002,24,5.e-8)
    assert np.max(abs(fine-coarse))<6.e-7
    if a==0:
        assert abs(fine[0]-1)<2.e-7 and abs(fine[2]-flat)<2.e-7
    else:
        assert 0<fine[1]<fine[0]<1 and fine[3]>7*(a*fine[0])**2
    print("a=%.2f dimensionless mass %.7f charge %.7f I %.7f tail %.7f"%(a,*fine))

# Orientation check in a Cartesian frame, independently of the radial reduction.
def flat_connection(x):
    r=np.linalg.norm(x)
    w=r/np.sinh(r)
    H=1/np.tanh(r)-1/r
    return H*x/r,(1-w)*np.cross(np.eye(3),x)/r**2
def bps(x):
    y,A=flat_connection(x)
    h=1.e-5
    pairs=[(flat_connection(x+h*e),flat_connection(x-h*e)) for e in np.eye(3)]
    grad_y=np.array([(p[0]-m[0])/(2*h) for p,m in pairs])
    grad_A=np.array([(p[1]-m[1])/(2*h) for p,m in pairs])
    D=grad_y+np.cross(A,y)
    def field(i,j):
        return grad_A[i,j]-grad_A[j,i]+np.cross(A[i],A[j])
    B=-np.array([field(1,2),field(2,0),field(0,1)])
    np.testing.assert_allclose(B,D,rtol=0,atol=1e-9)
for x in [[0.,0.,1.],[1.,-.5,.7],[-2.,.7,.4]]:
    bps(np.array(x))
print("PASS Cartesian B=-star(F) and D phi match on the flat BPS profile")
