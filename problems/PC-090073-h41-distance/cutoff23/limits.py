"""Bound the counters before matching, using exact unrestricted integers."""
from collections import defaultdict
from math import comb,prod
from pathlib import Path
import sys

from dispatch import jobs

if not __debug__:
    raise RuntimeError("Assertions required")


def verify(w):
    limit=defaultdict(list)
    largest=[0]*4
    for s in Path(f'plan{w}.txt').read_text().splitlines():
        i,j,q,c,a,k,*bs=s.split()
        i,j,q,c=map(int,(i,j,q,c))
        assert c<=200000000 and q<=30000000000
        largest=[max(x,y) for x,y in zip(largest,(q,c,max(map(int,a+''.join(bs))),
                                          max(sum(map(int,p)) for p in [a]+bs)))]
        total=0
        for p in bs:
            d=list(map(int,p))
            r=max(d)
            if not r:
                total+=41
                continue
            d.remove(r)
            total+=prod(comb(41,x) for x in d)
        limit[i,j].append(q*total*(1<<((i>=3)+(j>=3))))
    mx=max(sum(limit[i,j][lo:hi]) for n,i,j,lo,hi in jobs(w))
    assert mx<2**64
    print('Cutoff',w,'largest probe count, table, block, half',*largest)
    print('Pre-run uint64 bound per shard',mx)


if __name__=='__main__':
    for w in map(int,sys.argv[1:]):
        verify(w)
