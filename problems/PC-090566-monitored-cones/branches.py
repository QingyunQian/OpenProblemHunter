"""Finite diagnostic on normalized Born trajectories. Python 3.10+, NumPy."""
import numpy as np
from itertools import product
rng=np.random.default_rng(9173)
L=6
masks=[(0,2),(1,1),(1,3),(3,4)]
gates=[]
for t in range(4):
    for i in range(t%2,L-1,2):
        a=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
        u,r=np.linalg.qr(a)
        gates.append((t,i,u*np.diag(r)/abs(np.diag(r))))
ini=rng.normal(size=64)+1j*rng.normal(size=64)
ini/=np.linalg.norm(ini)
def run(out,phase):
    x=ini.copy().reshape((2,)*L)
    for t in range(4):
        for tt,i,u in gates:
            if t==tt:
                a=np.moveaxis(x,(i,i+1),(0,1))
                x=np.moveaxis((u@a.reshape(4,-1)).reshape(a.shape),(0,1),(i,i+1))
        for (tt,i),s in zip(masks,out):
            if t==tt:
                for k in (0,1):
                    ix=(slice(None),)*i+(k,)
                    x[ix]*=(-1)**(k*s) if phase else int(k==s)
    a=x.reshape(8,8)
    return a@a.conj().T
br,tw=([run(o,p) for o in product((0,1),repeat=len(masks))] for p in (False,True))
assert np.allclose(sum(br),np.mean(tw,axis=0))
f=lambda a: np.trace(a@a).real
p=np.array([np.trace(a).real for a in br])
assert abs(sum(p)-1)<1e-10
born=sum(f(a)/b for a,b in zip(br,p))
arr=[born**2/len(br),sum(map(f,br)),f(sum(br)),np.mean(list(map(f,tw)))]
print('Born purity',born,'comparison',arr)
assert all(a<=b+1e-12 for a,b in zip(arr,arr[1:]))
