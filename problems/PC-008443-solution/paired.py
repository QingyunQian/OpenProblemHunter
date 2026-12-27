# SPDX-License-Identifier: Apache-2.0
"""Evaluate the subgap signal at both signs of momentum."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from sine import np,pi,gates,propagate,project,configs
# One worker per mesh and incident helicity
keys=[(i,c,f) for i,c in [(6,.195),(8,.195),(9,.195),(6,.14),(7,.195)] for f in [1,-1]]
def shard(i):
    ix,cut,sign=keys[i]
    n,K,M,H=configs[ix]
    G=gates(n,H,M,2**-.5,sign*2**-.5)
    both=0
    count=0
    for j in range(K):
        k=2*pi*(j+.5)/48
        v,l=propagate(k,n,H,G,cut=cut,partner=True)
        if l:
            both+=project(v)
            count+=2*l
    np.savez('paired/%d.npz'%i,S=both/(48*H),num=count)
    print('saved',i,count,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='--pack':
        data=[];nums=[]
        for j in range(len(keys)):
            with np.load('paired/%d.npz'%j) as d:
                data.append(d['S']);nums.append(int(d['num']))
        np.savez('paired.npz',keys=keys,S=data,num=nums)
    else:
        rank,num=map(int,sys.argv[1:])
        Path('paired').mkdir(exist_ok=True)
        for j in range(rank,len(keys),num):shard(j)
        print('DONE',rank)
