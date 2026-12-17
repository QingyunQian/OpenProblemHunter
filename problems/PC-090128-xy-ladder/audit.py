"""Second calculation. Accumulate integer transition sums per target orbit."""
import gzip
from collections import defaultdict
from pathlib import Path
from functools import lru_cache

root=Path(__file__).resolve().parent
S=2**42
edges=[]
for i in range(128):
    if i%2==0:
        edges.append(((1<<i)+(1<<(i+1)),3))
    if i<126:
        edges.append(((1<<i)+(1<<(i+2)),1))
D=2**64-1
table=bytes(int(f"{i:08b}"[::-1],2) for i in range(256))
both=bytes(((i&85)*2+(i&170)//2) for i in range(256))


@lru_cache(maxsize=None)
def label(bits):
    v=bits.to_bytes(16,'big')
    w=v[::-1].translate(table)
    values={v,w,v.translate(both),w.translate(both)}
    return int.from_bytes(min(values),'big'),len(values)


def check(name,odd):
    total=0
    residual=defaultdict(int)
    used=set()
    n=0
    with gzip.open(root/name,'rt') as rows:
        for row in rows:
            h,x=row.split()
            b=int(h,16)
            a=int(x)
            j,m=label(b)
            if j!=b or j in used or (b^D).bit_count()!=64 or not a:
                raise ValueError('bad label')
            used.add(j)
            n+=m
            z=b^D
            if z&3!=3 or z>>126:
                raise ValueError('boundary')
            if b==0 and a!=S:
                raise ValueError('normalization')
            total+=a*a*m
            for pair,strength in edges:
                if z&pair not in (0,pair):
                    y,_=label(b^pair)
                    residual[y]+=m*a*strength
    if (0 in used)==odd:
        raise ValueError('wrong wall sector')
    if odd:
        residual[0]-=S
    sq=0
    for y,value in residual.items():
        m=label(y)[1]
        q,r=divmod(value,m)
        if r:
            raise ValueError('nonconstant orbit')
        sq+=m*q*q
    print(name,n,total,sq,flush=True)
    label.cache_clear()
    return n,total,sq


if __name__=='__main__':
    if check('odd.txt.gz',True)!=(609504,139893786157007282589908,18188603970479513205973732):
        raise ValueError('odd discrepancy')
    if check('even.txt.gz',False)!=(213797,22381828940286293012781004,3098771352521152380):
        raise ValueError('even discrepancy')
    print('Both integer identities verified by orbit totals.')
