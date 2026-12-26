# SPDX-License-Identifier: Apache-2.0
"""Three unit disks, slight eclipse. Deterministic quadrature, not enclosure."""
import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc
C=np.array([[-6.,0.],[0.,1.95],[6.,0.]])
def scatter(a,b,nmax=12):
    v=np.column_stack([np.cos(a),np.sin(a)])
    p=b[:,None]*np.column_stack([-v[:,1],v[:,0]])-25*v
    n=np.zeros(len(b),np.int64)
    code=n.copy()
    J=np.ones(len(b))
    D=np.zeros(len(b))
    act=np.arange(len(b))
    for _ in range(nmax):
        if len(act)==0:
            break
        off=C[None,:,:]-p[act,None,:]
        vv=v[act,None,:]
        t=(off*vv).sum(-1)
        z=1-(off[:,:,0]*vv[:,:,1]-off[:,:,1]*vv[:,:,0])**2
        d=t-np.sqrt(np.maximum(z,0))
        d[(d<1.e-9)|(z<=0.)]=np.inf
        j=np.argmin(d,axis=1)
        h=d[np.arange(len(j)),j]
        valid=np.isfinite(h)
        act,j,h=act[valid],j[valid],h[valid]
        p[act]+=h[:,None]*v[act]
        nu=p[act]-C[j]
        nu/=np.linalg.norm(nu,axis=1)[:,None]
        inc=-(nu*v[act]).sum(1)
        assert np.all(inc>0.)
        J[act]+=h*D[act]
        D[act]+=2*J[act]/inc
        v[act]+=2*inc[:,None]*nu
        n[act]+=1
        code[act]=4*code[act]+j+1
    return n,code,np.arctan2(v[:,1],v[:,0]),D,p[:,1]*v[:,0]-p[:,0]*v[:,1]

grid=qmc.Sobol(d=2,scramble=True,seed=281).random_base2(19)
a,b=2*np.pi*grid[:,0],4*ndtri(grid[:,1])
n,c,out,D,bout=[np.concatenate(x) for x in zip(*[
    scatter(i,j) for i,j in zip(np.split(a,16),np.split(b,16))])]
assert n.max()<12
assert np.all(D[n>0]>=2*9.**(n[n>0]-1))
print("n   all     east      north     west      south")
sector=(np.floor((out+np.pi/4)/(np.pi/2)).astype(int)%4)
for k in range(n.max()+1):
    print(k,*["%.7f"%x for x in [np.mean(n==k)]+[np.mean((n==k)&(sector==j)) for j in range(4)]])
ix=np.flatnonzero((n>=2)&(n<=4)&(D<1500.))[:1200]
assert len(ix)==1200
h=2.e-7
left=scatter(a[ix],b[ix]-h)
right=scatter(a[ix],b[ix]+h)
assert np.array_equal(left[1],c[ix]) and np.array_equal(right[1],c[ix])
slope=np.abs(np.sin(right[2]-left[2])/(2*h))
assert np.max(np.abs(slope/D[ix]-1))<2.e-5
back=scatter(out[ix]+np.pi,-bout[ix])
assert np.array_equal(back[0],n[ix])
assert np.max(np.abs(back[4]+b[ix]))<1.e-7
print("Jacobian and reversal checks passed",len(ix))
# Rays leave the left disk horizontally at two nearby heights.
y=np.array([.98,.94])
nx=np.sqrt(1-y*y)
vin=np.column_stack([1-2*nx*nx,-2*nx*y])
aa=np.arctan2(vin[:,1],vin[:,0])
bb=y*vin[:,0]-(-6+nx)*vin[:,1]
assert list(scatter(aa,bb,2)[1])==[4+2,4+3]
print("first two symbols on either side of eclipse: 12, 13")
for N in [4,6,8,10]:
    print("n >= %d, all-angle upper bound %.9g"%(N,
        2*np.pi*3/(8*np.sqrt(2*np.pi))*(2/9)**(N-1)/(1-2/9)))
