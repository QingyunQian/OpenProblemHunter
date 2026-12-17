import numpy as np
from hop import relax
import sys
def read(f):
    p=np.loadtxt(f)
    z=p[:,0]+1j*p[:,1]
    return z[np.argsort(-abs(z))]
A=read("result/x600.txt")
s=int(sys.argv[1]); rng=np.random.default_rng(s)
record=np.inf
for it in range(int(sys.argv[2])):
    n=700
    b=217
    q=99+[0,1,-1,0,0,1][s%6]
    m=79+[0,0,0,1,-1,1][s%6]
    sizes=[b,q,m,rng.integers(64,68),rng.integers(54,58),rng.integers(45,49)]
    if it%4==0:sizes[4]=514-sum(sizes[:4]);sizes=sizes[:5]
    elif it%4==1:sizes[5]=562-sum(sizes[:5])
    elif it%4==2:sizes.append(603-sum(sizes))
    else:sizes=sizes[:4]
    radii=[1,.947,.886,.817,.74,.655,.567]
    rings=[]
    for i,k in enumerate(sizes):
        z=radii[i]*np.exp(1j*(rng.uniform(0,2*np.pi)+2*np.pi*np.arange(k)/k))
        rings.append(z)
    x=A[-(n-sum(sizes)):]
    if it%4==3:x=x*(.734/max(abs(x)))
    else:x=x*.925
    rings.append(x)
    z=np.concatenate(rings)
    p=np.c_[z.real,z.imag]
    X,f,g,_=relax(p,b,430)
    if f<record+.15:X,f,g,_=relax(X,b,920)
    if f<record-1e-7:
        record=f
        print("energy",s,it,f,g,sizes,flush=True)
        np.savetxt("best%d.txt"%s,X,fmt='%.17g')
        if f<356599.6389:break
