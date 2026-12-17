"""Search only. Compression by leg exchange and spin-flipped reflection."""
import sys,time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import lsqr

L=32
N=4*L
D=(1<<(2*L))-1
rung=((1<<N)-1)//3
leg=(1<<(N-2))-1
flip=[int(f'{i:08b}'[::-1],2) for i in range(256)]
def rev(x):
    return int.from_bytes(x.to_bytes(N//8,'little').translate(bytes_flip),'big')
bytes_flip=bytes(flip)
def swap(x):
    return ((x&rung)<<1)|((x>>1)&rung)
def orbit(x):
    y=swap(x)
    return {x,y,rev(x),rev(y)}
def adj(x):
    y=x^D
    for k,mask,b in ((1,rung,3),(2,leg,1)):
        z=(y^(y>>k))&mask
        while z:
            i=z&-z
            yield x^(i|(i<<k)), b
            z^=i
def advance(before):
    rep={}
    after=[]
    mul=[]
    ptr=[0]
    rows=[]
    amp=[]
    for x in before:
        for y,a in adj(x):
            if y not in rep:
                S=orbit(y)
                for v in S:rep[v]=len(after)
                after.append(min(S))
                mul.append(len(S))
            rows.append(rep[y])
            amp.append(a)
        ptr.append(len(rows))
    matrix=sp.csc_matrix((amp,rows,ptr),shape=(len(after),len(before)),dtype=np.float64)
    matrix.sum_duplicates()
    return after,np.array(mul),matrix
def run(depths,nit):
    before,mul=[0],np.ones(1)
    start=time.monotonic()
    for d in range(max(depths)+1):
        after,m,A=advance(before)
        if d in depths:
            print(d,len(before),sum(mul),len(after),sum(m),'nnz',A.nnz,'elapsed',time.monotonic()-start,flush=True)
            H=(sp.diags(1/np.sqrt(m))@A@sp.diags(np.sqrt(mul))).tocsr()
            if d%2:
                rhs=np.zeros(len(after))
                rhs[after.index(0)]=1
                op=H
                damp=0.
            else:
                wall=before.index(0)
                rhs=-H[:,wall].toarray().ravel()
                op=H.copy()
                op.data[op.indices==wall]=0.
                op.eliminate_zeros()
                damp=2/float(sys.argv[1])
            t=time.monotonic()
            z,flag,its,r,n,*_=lsqr(op,rhs,damp=damp,atol=1.e-11,btol=1.e-11,iter_lim=nit)
            if d%2:
                f=z
                value=np.linalg.norm(rhs-H@f)**2
                denom=np.linalg.norm(f)**2
            else:
                f=z.copy(); f[wall]=1
                value=1./(f@f+np.linalg.norm(H@f)**2/damp**2)
                denom=1./(f@f)
            coeff=f/np.sqrt(mul)
            order=np.argsort(before)
            np.save(f'v{d}-{nit}-{sys.argv[1]}.npy',coeff[order])
            print('result',d,its,flag,value,denom,'seconds',time.monotonic()-t,flush=True)
        before,mul=after,m
if __name__=='__main__':run(list(map(int,sys.argv[3:])),int(sys.argv[2]))
