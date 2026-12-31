"""First passage on a contact network. NumPy + SciPy."""
import numpy as np
from itertools import product
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
def solve(aspect,sigma=0.,D=(5.,1.,2.),turn=3.,reg=5.,uniform=False,first=False,basal_only=False,kb=8.,ks=8.,green=False):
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
            R[i,j]=(kb if j==0 else ks)*drag[j] if not green else 0.
        total=R[i].sum()
        for target,a in near:
            rate=a*np.exp((u-energy(*target))/2)
            A[i,idx[target]]-=rate
            total+=rate
        A[i,i]=total
    A=A.tocsr()
    if green:
        j=[idx[0,0,0,0],idx[0,2,0,0]]
        Z=spsolve(A,np.eye(len(A.indptr)-1)[:,j])
        G=Z[j,:];q=ini@Z
        return G,q,drag
    P=spsolve(A,R)
    assert np.min(P)>-1.e-9 and np.max(abs(P.sum(1)-1))<1.e-9
    assert np.max(abs(A@P-R))<1.e-9 and abs(ini.sum()-1)<1.e-10
    z=ini@P
    return z[:3]/z[:3].sum(),1-z[3]

def params(shape,d):
    G,q,m=solve(shape,D=(d,1,2),green=True)
    b,s=q
    return np.array([b,b*G[1,1]-s*G[1,0],s,s*G[0,0]-b*G[0,1]])
def share(p,k,l):
    a,b,c,d=p
    return (a/l+b)/(a/l+b+c/k+d)
for shape in [.25,1,4]:
    for d in [3,4,5]:
        par=params(shape,d)
        assert min(par)>0
        for k,l in [(8,8),(2,32),(32,2)]:
            p=share(par,k,l)
            assert abs(p-solve(shape,D=(d,1,2),kb=k,ks=l)[0][0])<2e-10
        print("shape depth",shape,d,"coeff",*par,"basal share min base max",
            *(share(par,k,l) for k,l in [(2,32),(8,8),(32,2)]))
    a=params(shape,3)
    b=params(shape,5)
    print("change at equal rates",share(b,8,8)-share(a,8,8))

# Shared-hazard inverse check using two shapes and an independent third prediction.
for d in [3,4,5]:
 p=np.array([params(j,d) for j in [.25,1,4]])
 for k,l in [(2,32),(8,8),(32,2)]:
    obs=np.array([solve(j,D=(d,1,2),kb=k,ks=l)[0][0] for j in [.25,1,4]])
    odds=obs/(1-obs)
    A=np.c_[p[:,0],-odds*p[:,2]]
    y=odds*p[:,3]-p[:,1]
    inv=np.linalg.solve(A[:2],y[:2])
    assert max(abs(A@inv-y))<1.e-8 and max(abs(inv-[1/l,1/k]))<1.e-7
    print("inverse",d,k,l,inv,"condition",np.linalg.cond(A[:2]),"third residual",abs(A[2]@inv-y[2]))
