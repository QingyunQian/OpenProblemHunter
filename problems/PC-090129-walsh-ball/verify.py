"""PC-90129. Boundary certificate for an operator-norm ball of radius 1/9.
Python 3.10+ standard library. No eigenvalue computation or floats.
"""
from itertools import product
from pathlib import Path
from math import isqrt
from collections import Counter
import hashlib

def mul(a,b):
    x,y=a
    u,v=b
    return x*u-y*v,x*v+y*u

def bar(a):return a[0],-a[1]

def sub(a,b):return a[0]-b[0],a[1]-b[1]

def prod(a,b,k):
    # Gaussian integer a*b multiplied by i^k
    r,s=mul(a,b)
    return [(r,s),(-s,r),(-r,-s),(s,-r)][k%4]

def inertia(M):
    """Positive eigenvalue count by leading minors. Reject zero pivots."""
    prev=1
    count=0
    for k in range(8):
        p,imag=M[k][k]
        assert imag==0 and p!=0
        count+=int((p>0)==(prev>0))
        for i in range(k+1,8):
            for j in range(k+1,i+1):
                a,b=M[i][j]
                x,y=mul(M[i][k],bar(M[j][k]))
                u,r=divmod(p*a-x,prev)
                v,s=divmod(p*b-y,prev)
                assert r==s==0
                M[i][j]=(u,v)
        prev=p
    return count

def point(axis,level,coords):
    # Fixed face +17/40. Other coordinates have half-width h=17/q.
    d=1<<level
    q=40*d
    p=list(coords)
    p.insert(axis,d)
    return q,[17*j for j in p]

def check(axis,level,coords,c):
    q,p=point(axis,level,coords)
    z=[(q,s*r) for r in p for s in (1,-1)]
    a,b=c
    assert a*a+b*b>0
    # C is strictly larger than 2*sqrt(8)*|c|*(1/9+34/q).
    C=isqrt(32*(a*a+b*b)*(q+306)**2)//(9*q)+1
    assert (9*q*C)**2>32*(a*a+b*b)*(q+306)**2
    def entry(i,j):
        # L=K*(sqrt(8) H8), K=diag(1,1,i,-i) tensor [[0,1],[-1,0]].
        phase=(0,0,1,3)[i//2]+2*((i&1)+((i^1)&j).bit_count())
        return mul(c,prod(z[i],z[j],phase))
    M=[]
    for i in range(8):
        row=[]
        for j in range(i+1):
            x,y=entry(i,j)
            u,v=entry(j,i)
            row.append((x+u-(C*(q*q+z[i][1]**2) if i==j else 0),y-v))
        M.append(row)
    r=inertia(M)
    assert r>=5,(axis,level,coords,c,r)
    return r

signs=list(product((-1,1),repeat=3))
def main():
    path=Path(__file__).with_name('faces.txt')
    print('faces.txt SHA256',hashlib.sha256(path.read_bytes()).hexdigest())
    rows=iter(path.read_text().splitlines())
    hist=Counter()
    def visit(axis,level,coords):
        assert level<=16
        row=next(rows)
        if row=='*':
            for s in signs:
                visit(axis,level+1,tuple(2*x+v for x,v in zip(coords,s)))
        else:
            a,b=map(int,row.split())
            r=check(axis,level,coords,(a,b))
            hist[axis,level,r]+=1
    for axis in range(4):
        visit(axis,0,(0,0,0))
        print('positive face',axis,'by depth',dict(sorted(Counter({d:sum(v for (k,j,r),v in hist.items() if j==d and k==axis) for k,d,r in hist if k==axis}).items())))
    assert next(rows,None) is None
    print('PASS. Leaves',sum(hist.values()),'minimum positive inertia',min(r for _,_,r in hist))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    main()
