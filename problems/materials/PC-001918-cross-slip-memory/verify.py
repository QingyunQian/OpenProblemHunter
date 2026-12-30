"""A generating function for plane-residence localization. Dimensionless diffusion time."""
import numpy as np
from scipy.linalg import expm
from scipy.integrate import quad
from math import comb
def run(n,B,C,q,drive):
    # State order is (plane, number of atoms in the plane-0 sector).
    a=np.exp(q)/(1+np.exp(q))
    p=np.array([comb(n,k)*.5**n for k in range(n+1)])
    S=2*(n+1)
    Q=np.zeros((S,S))
    x=np.repeat([1.,-1.],n+1)
    h=np.r_[np.arange(n+1),np.arange(n,-1,-1)]
    hop=2.*np.exp(-B-C-q*h)
    for i in range(S):
        b,k=divmod(i,n+1)
        o=b*(n+1)
        f=a if b==0 else 1-a
        if k<n: Q[i,i+1]+=(n-k)*f
        if k>0: Q[i,i-1]+=k*(1-f)
        Q[i,o:o+n+1]+=drive*p
        Q[i,(1-b)*(n+1)+k]+=hop[i]
        Q[i,i]-=Q[i].sum()
    assert abs(Q.sum(1)).max()<1e-10
    L=Q.T.copy()
    L[-1,:]=1.
    pi=np.linalg.solve(L,np.eye(S)[-1])
    assert np.min(pi)>0 and abs(pi@Q).max()<1e-10 and abs(pi@x)<1e-10
    if drive==0:
        e=np.exp(q*h)*np.tile(p,2)
        assert np.max(abs(pi-e/e.sum()))<1e-11
        assert np.max(abs(pi[:,None]*Q-pi*Q.T))<1e-11
    return pi,h,hop,x,Q
def loc(pi,x,Q,T):
    z=np.zeros_like(Q)
    I=np.eye(len(Q))
    M=np.block([[Q,I,z],[z,z,I],[z,z,z]])
    val=2*(pi*x)@expm(T*M)[:len(Q),2*len(Q):]@x/T**2
    assert -1e-10<=val<=1+1e-10
    return val
print("drive case aligned stationary_rate first_wait refresh_meanfield localization")
for drive in [0.,.1,1.,10.,100.]:
    for label,n,C,q in [('clean',0,0,0),('carbon',0,.7,0),
                         ('H',4,0,.35),('both',4,.7,1.2)]:
        pi,h,hop,x,Q=run(n,.3,C,q,drive)
        b=n+1
        wait=pi[:b]@np.linalg.solve(-Q[:b,:b],np.ones(b))/pi[:b].sum()
        hbar=n*(np.exp(q)/(1+np.exp(q))+.5*drive)/(1+drive)
        mf=2*np.exp(-.3-C-q*hbar)
        T=10/max(drive,.1)
        v=loc(pi,x,Q,T)
        if n==0:
            y=2*T*hop[0]
            assert abs(v-2*(y-1+np.exp(-y))/y**2)<1e-9
        if drive==1 and n==4:
            val=quad(lambda t: (T-t)*(pi*x)@expm(t*Q)@x,0,T,epsabs=1e-11)[0]*2/T**2
            assert abs(v-val)<1.e-10
        print('%5g %-6s %.5f %.6f %.6f %.6f %.6f'%(drive,label,pi@h,pi@hop,wait,mf,v))
        if label=='both' and drive>0:
            relrate=2*np.exp(-.3-C)*(2/(1+np.exp(q)))**n
            def relaxed(t):
                y=2*t*relrate
                return 2*(y+np.expm1(-y))/y**2
            A=np.array([[-relrate,relrate],[relrate,-relrate]])
            assert abs(relaxed(T)-loc(np.array([.5,.5]),np.array([1.,-1.]),A,T))<1e-10
            print('P S relaxed lagged-minus-relaxed fixed10_lagged fixed10_relaxed',
                  np.round([drive,T,relaxed(T),v-relaxed(T),loc(pi,x,Q,10.),relaxed(10.)],7))
