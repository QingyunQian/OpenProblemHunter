"""Mechanical susceptibility versus the first scattered displacement."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.linalg import eigh
def probe(N,seed):
    L=N**(1/3)
    rng=np.random.default_rng(seed)
    x=rng.random((N,3))*L
    pairs=cKDTree(x,boxsize=L).query(x,k=13)[1][:,1:]
    bonds=np.unique(np.sort(np.c_[np.arange(N).repeat(12),pairs.ravel()],axis=1),axis=0)
    a,b=bonds.T
    dx=x[a]-x[b]
    dx-=L*np.rint(dx/L)
    k=np.exp(.4*rng.normal(size=len(a)))
    v=dx/np.linalg.norm(dx,axis=1)[:,None]
    H=np.zeros((3*N,3*N))
    for i in range(3):
        for j in range(3):
            u=k*v[:,i]*v[:,j]
            for s,t,sg in [(a,a,1),(b,b,1),(a,b,-1),(b,a,-1)]:
                np.add.at(H,(3*s+i,3*t+j),sg*u)
    d,V=eigh(H,overwrite_a=True,check_finite=False,driver='evd')
    if max(abs(d[:3]))>1.e-9 or d[3]<1.e-8:raise ArithmeticError
    d,V=d[3:],V[:,3:]
    # Static response to a unit site force with neutralizing background.
    eig=V.reshape(N,3,-1)
    Z=eig/np.sqrt(d)
    val,vec=np.linalg.eigh(Z@Z.transpose(0,2,1))
    soft=np.argsort(-val[:,-1])[:N//20]
    f=np.einsum('ij,ijk->ik',vec[soft,:,-1],eig[soft])
    weight=(f*f/d)/val[soft,-1,None]
    response=(f/d)@V.T
    shape=(response.reshape(len(soft),N,3)**2).sum(2)
    site=shape[np.arange(len(soft)),soft]/shape.sum(1)
    # projection onto the space of first-shell acoustic displacements
    U=[]
    for j in range(3):
        for fun in [np.sin,np.cos]:
            y=fun(x[:,j]*2*np.pi/L)
            for l in range(3):
                U.append(np.outer(y-y.mean(),np.eye(3)[l]).ravel())
    Q=np.linalg.qr(np.array(U).T)[0]
    ac=((Q.T@V)**2).sum(0)
    mixed=(weight@ac)
    disp=weight/d
    disp=disp/disp.sum(1,keepdims=True)
    eff=1/(disp**2).sum(1)
    overlap=disp@ac
    degree=np.bincount(bonds.ravel())
    picked=np.zeros(N,bool)
    picked[soft]=True
    controls=[]
    for i in soft:
        ix=np.where(~picked & (degree==degree[i]))[0]
        if not len(ix):raise ArithmeticError
        controls.append(ix)
    fpart=1/(weight**2).sum(1)
    Y=np.array(U)[[i for i in range(18) if i//6!=i%3]].T
    coeff=V.T@Y
    omega=np.sqrt(d[np.searchsorted(np.cumsum((coeff**2).sum(1)),.5*(coeff**2).sum())])
    def ratio(z):
        power=(z.reshape(N,3,-1)**2).sum((1,2))
        return power[soft].mean()/power.mean(),power[soft].mean()/np.mean([power[ix].mean() for ix in controls])
    def power(s):
        Z=V@((np.sin(np.sqrt(d)*2*np.pi*s/omega)/np.sqrt(d))[:,None]*coeff)
        return ratio(Z-Q@(Q.T@Z))
    init=V@(d[:,None]*coeff)
    out=[np.median(site),np.median(fpart),np.median(mixed),omega,
         *ratio(init-Q@(Q.T@init)),*power(.001),*power(.125),*power(.5),*power(1.),np.median(eff),np.median(overlap)]
    if abs(out[4]-out[6])>.003:raise ArithmeticError
    print(N,seed,*(f"{v:.4f}" for v in out),flush=True)
print("N seed core_fraction susceptibility_modes shell_overlap omega (all,degree-matched)x(initial 0.001T 0.125T 0.5T T) displacement_modes displacement_overlap")
for N in (512,1000):
    for s in range(7,11):probe(N,s)
