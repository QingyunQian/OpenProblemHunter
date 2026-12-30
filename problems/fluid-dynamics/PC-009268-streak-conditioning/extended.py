"""Moment sums and counts for several masks, in separate restart blocks.
SPDX-License-Identifier: Apache-2.0
"""
from pathlib import Path
import numpy as np
import sys
r=np.array([2,3,4,5,6,8,10,12,15,18,22,26,32,40,50,60,70,80,90,100,110,120,130,140,150,160])
lag=np.array([1,2,3,4,6,8,10,12,15,18,21,24,28,32,36,40,45,50,55,60,65,70,75,80,85,90,95,100,105,110,115,120,125])
codes=np.arange(64)
sel=np.vstack((np.ones(64,int),*((codes>>j)&1 for j in range(6))))
def moments(F,M,steps,wrap):
    # F length x sample, M 3 x length x sample
    n=F.shape[0]
    if wrap:
        F=np.concatenate([F,F[:steps[-1]]])
        M=np.concatenate([M,M[:,:steps[-1]]],axis=1)
    count=np.cumsum(M,axis=1,dtype=np.int16)
    tot=[]
    for j in steps:
        k=n if wrap else n-j
        ep=np.maximum(M[:,:k],M[:,j:j+k])
        path=(count[:,j:j+k]-count[:,:k]+M[:,:k])>0
        code=(ep[0]+2*ep[1]+4*ep[2]+8*path[0]+16*path[1]+32*path[2]).astype(np.int64).ravel()
        d=abs(F[j:j+k]-F[:k]).astype(np.float64).ravel()
        d2=d*d
        sums=[np.bincount(code,minlength=64)]
        for p in range(2,9):
            sums.append(np.bincount(code,weights=d2,minlength=64))
            d2*=d
        tot.append(sel@np.array(sums).T)
    return np.array(tot)
def measure(file):
    a=np.load(file)
    V,S=a['vel'],a['along'].transpose(1,0,2)
    A=sum(moments(V[:,:,j],S,lag,False) for j in range(2))
    E,M=a['fields'],a['masks'].transpose(1,0,2,3)
    B=0
    for axis in (0,1):
        # axis 0 separates in y and uses x velocity. axis 1 reverses these.
        F=np.moveaxis(E[:,axis],axis+1,0).reshape(320,-1)
        mask=np.moveaxis(M,axis+2,1).reshape(3,320,-1)
        B+=moments(F,mask,r,True)
    return A,B,a['diagnostic']
if __name__=='__main__':
    out=[]
    for path in sorted(Path(sys.argv[1]).glob('run*.npz')):
        out.append(measure(path))
        print(path.name,flush=True)
    A,B,D=map(np.array,zip(*out))
    np.savez_compressed(sys.argv[2],L=A,E=B,diagnostic=D,r=r,lag=lag)
