"""Check the exact Favre identity on manufactured moment data, one spatial direction.
The two streams transport their labels exactly. This is not a kinetic simulation."""
import numpy as np
s,w=np.polynomial.legendre.leggauss(64)
W=w*(1-s*s)**3
W=W/W.sum()
def test(x,t,r,e=.04):
    y=x+r*s
    v=np.array([[1.],[-1.]])
    a,b=y-t,y+t
    n=np.array([1+.3*np.sin(a),.7+.2*np.cos(2*b)])
    label=np.array([np.sin(a),np.cos(2*b)])
    psi=np.cos(y-.5*t)
    mom=(label-psi)/e
    def avg(q):
        return np.sum(n*W*q)/np.sum(n*W)
    U,H,P=map(avg,[v,psi,mom])
    L=avg(label)
    assert abs(L-H-e*P)<1e-12
    G=6*s/((1-s*s)*r)
    rhs=-avg(G*(v-U)*(psi-H))-e*avg(G*(v-U)*(mom-P))
    return L,U,rhs
for r in (.02,.1,.5):
    err=[]
    dt=1e-5
    for x in np.arange(0,6.2,.1):
        t=.3
        _,u,R=test(x,t,r)
        D=(test(x+dt*u,t+dt,r)[0]-test(x-dt*u,t-dt,r)[0])/(2*dt)
        err.append(abs(D-R))
    print("radius, maximum residual",r,max(err))
    assert max(err)<1e-8
for h in [1.,.5,1/3]:
    for size in (30,300,3000):
        eps=.04/size
        r=eps**(1/(1+h))
        assert abs(r**h-eps/r)<1e-13
        print("h, size, filter, common power (coefficients omitted)",h,size,r,r**h)
