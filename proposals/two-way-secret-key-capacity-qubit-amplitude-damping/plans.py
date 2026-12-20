"""Independently evaluate the pinned action data in Zhang and Cui, #3269.
Usage: python3 plans.py /path/to/choices.txt
"""
from math import comb, log2
from functools import lru_cache
import sys,json,hashlib
from pathlib import Path
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="f9aeb8bcb1452722ee337eb5e8cb15ce9625c311675558e35c91c54b9988d135"
acts={}
for row in raw.splitlines():
    n,m,k,f,d,i=map(int,row.split())
    assert (n,m,k) not in acts
    acts[n,m,k]=(f,d,i)
@lru_cache(None)
def val(n,x,y):
    if x==n or y==0:return 0
    if x==y:return log2(comb(n,x))
    if x+y>n:x,y=n-y,n-x
    flip,d,i=acts[n,x,y]
    if d==0:
        assert i==flip==0
        return max(0,log2(comb(n,x)/comb(n,x-y)))
    if flip:x,y=n-y,n-x
    assert 0<d<n and 0<i<x and i<=d and x-i<=n-d
    return sum(comb(i,j)*comb(x-i,y-j)/comb(x,y)*(val(d,i,j)+val(n-d,x-i,y-j)) for j in range(max(0,y-x+i),min(i,y)+1))
out=[]
for n,m in [(140,58),(140,56),(80,32),(120,48),(132,51),(138,53),(138,52),(60,20),(108,36),(6,2)]:
    row=[val(n,m,k) for k in range(m+1)]
    out.append([n,m,row])
    print(n,m,sum(comb(m,k)*v for k,v in enumerate(row))/2**m/n)
Path('roots.json').write_text(json.dumps(out)+'\n')
