"""First passage on a contact network. NumPy + SciPy."""
import numpy as np
from itertools import product
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
def solve(aspect,sigma=0.,D=(5.,1.,2.),turn=3.,reg=5.,uniform=False,first=False,basal_only=False):
    # a=hexagon side, H=sqrt(3)*a*aspect (height/flat width).
    # side/basal total area ratio 2*aspect
    f=1/(1+2*aspect)
    g=np.array([f*f,2*f*(1-f),(1-f)**2])
    # roughness of basal surfaces only, mean protrusion in decay lengths
    hits=np.array([2,1,0])
    d=np.array(D)*np.exp(-sigma*hits)
    drag=np.exp(-2*sigma*hits)
    states=list(product(range(9),range(3),range(6),range(6)))
    idx={s:i for i,s in enumerate(states)}
    A=lil_matrix((len(idx),len(idx)))
    R=np.zeros((len(idx),4))
    ini=np.zeros(len(idx))
    def energy(r,j,t,x):
        return -d[j]*np.exp(-r/2)*(1+.12*(np.cos(np.pi*t/3)+np.cos(np.pi*x/3)))
    for i,(r,j,t,x) in enumerate(states):
        if r==6: ini[i]=g[j]/36
        if first and r==0:
            R[i,j]=1
            A[i,i]=1
            continue
        u=energy(r,j,t,x)
        near=[]
        if r<8: near.append(((r+1,j,t,x),4.))
        else: R[i,3]=4.
        if r: near.append(((r-1,j,t,x),4.))
        for k in (j-1,j+1):
            if 0<=k<=2: near.append(((r,k,t,x),turn*g[k]))
        for step in [-1,1]:
            near.append(((r,j,(t+step)%6,x),reg*drag[j]))
            near.append(((r,j,t,(x+step)%6),reg*drag[j]))
        if r==0 and t==0 and x==0 and (j!=1 or uniform) and (not basal_only or j==0):
            R[i,j]=8.*drag[j]
        total=R[i].sum()
        for target,a in near:
            rate=a*np.exp((u-energy(*target))/2)
            A[i,idx[target]]-=rate
            total+=rate
        A[i,i]=total
    A=A.tocsr()
    P=spsolve(A,R)
    assert np.min(P)>-1.e-9 and np.max(abs(P.sum(1)-1))<1.e-9
    assert np.max(abs(A@P-R))<1.e-9 and abs(ini.sum()-1)<1.e-10
    z=ini@P
    return z[:3]/z[:3].sum(),1-z[3]
for ar in [.25,1,4]:
    f=1/(1+2*ar)
    p,y=solve(ar,D=(2,2,2),uniform=True)
    assert np.allclose(p,[f*f,2*f*(1-f),(1-f)**2])
    p,y=solve(ar,D=(2,2,2),turn=0)
    assert abs(p[0]-1/(1+4*ar**2))<1.e-10
    for h in [0.,.25,.5]:
        a,b=solve(ar,h,first=True)
        p,y=solve(ar,h)
        c,_=solve(ar,h,turn=0)
        e,_=solve(ar,h,reg=.5)
        print('shape %.2f rough %.2f contact BB/BS/SS'% (ar,h),np.round(a,5),
              'yield BBjoined no-turn slow-reg',np.round([y,p[0],c[0],e[0]],6))
print('limiting anisotropy control: same facets with stronger basal well')
for ar in [.25,1,4]:
    print(ar,solve(ar,D=(13,1,2))[0])

for ar in (.25,1.,4.):
    shares,y=solve(ar,D=(5.,-1.,-2.),basal_only=True)
    assert shares[0]==1 and y>0
    print('side repulsion and only BB sink',ar,shares,y)
