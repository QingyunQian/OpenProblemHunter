"""Dendrite, synapse and soma. First output in a finite refractory trial."""
import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.stats import binom, poisson
from itertools import product
n=12
u=1.
w=.01
def D(m,common,u=1.):
    a=1 if common else n
    b=np.arange(a+1)
    p=binom.pmf(b,a,.5)
    v=[p@poisson.sf(m-1,u*(1+.12*x+.7*(2*b/a-1))) for x in [-1,1]]
    return (v[1]-v[0])/np.sqrt(np.mean([z*(1-z) for z in v]))
def peak(t,d,s,g):
    a=np.array([[-1/t,0,0,0],[5/t,-5/t,0,0],[0,1,-1/d-g,g],[0,0,g,-1/s-g]])
    def F(z):return expm(a*z)[:,0]
    b=brentq(lambda z:(a@F(z))[3],1e-4,20)
    h=F(b)[3]
    lo=min(F(b-w/2)[3],F(b+w/2)[3])
    assert b>w and b+w<25 and lo<=h+1e-10
    return h,lo,b
print("m D_ind D_shared ratio")
for m in range(1,31):
    a,b=D(m,False),D(m,True)
    print(m,'%.8g %.8g %.8g'%(a,b,b/a))
print("tau_decay tau_dend tau_soma g peak lower peak_time m m_at_fixed_charge")
seen=0
for t,d,s,g in product([.4,.6,1.,1.6,2.5],[1.,3.],[1.,3.],[1.,3.]):
    h,lo,z=peak(t,d,s,g)
    def group(scale):
        m=int(np.ceil(1/(h*scale)))
        assert (m-1)*h*scale < 1-1e-6 and m*lo*scale > 1+1e-6
        return m
    m=group(1.)
    j=group(1/t)
    assert max(m,j)<=30
    seen+=1
    print(t,d,s,g,'%.8f %.8f %.5f'%(h,lo,z),m,j)
print("checked",seen)

for m in (3,4,5,6,7):
    def gain(lam): return D(m,True,lam)/D(m,False,lam)
    grid=np.linspace(.25,3,221)
    vals=np.array([gain(x) for x in grid])
    cut=[brentq(lambda u:gain(u)-1,x,y) for x,y,p,q in zip(grid,grid[1:],vals,vals[1:]) if (p-1)*(q-1)<0]
    print('order, ratios .25 .5 .75 1 1.25 1.5 2 3, crossings on scan',m,*[round(gain(r),6) for r in [.25,.5,.75,1,1.25,1.5,2,3]],cut)
