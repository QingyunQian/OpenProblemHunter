"""Raw-position integer diagonal walks, with one spin reversed from full polarization."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
def trace(n,j,f):
    # (x,y) equivalent to (x-a,y+b); second period (0,h).
    a,b,h={18:(3,3,6),20:(2,4,10)}[n]
    def idx(x,y):return (x%a)*h+(y+b*(x//a))%h
    D=[(1,0),(0,1),(-1,0),(0,-1)]
    nbr=[[idx(x+u,y+v) for u,v in D] for x in range(a) for y in range(h)]
    pairs=[(r,t) for r in range(n) for t in (range(n) if f else [n]) if t!=r]
    ids={rt:i for i,rt in enumerate(pairs)}
    A=[]
    for i,(r,t) in enumerate(pairs):
        row=[(ids[y,r if y==t else t], -40 if n==18 and y==t else 40) for y in nbr[r]]
        if f:
            moves=[y for y in nbr[t] if y!=r]
            row.extend((ids[r,y],-j) for y in moves)
            row.append((i,j*len(moves)))
        A.append(row)
    # Multiply by 8*(-5H), omitting the constant per-hole spin-sector shift.
    # Return 8^K K! / n times the Taylor trace.
    K=160
    assert max(sum(abs(v) for _,v in row) for row in A)<=320
    assert F(2*40**(K+1),factorial(K+1))<F(1,10**26)
    total=0
    for start,(r,t) in enumerate(pairs):
        if r:break
        v=[0]*len(pairs);v[start]=1
        part=1
        for k in range(1,K+1):
            v=[sum(v[i]*weight for i,weight in row) for row in A]
            part=8*k*part+v[start]
        total+=part
    return total
def verify():
    for n,files in ((18,['r18f05']),(20,['phys20f04'])):
        for j in (6,10,20):
            z=[F(0),F(0)]
            for name in files:
                for line in Path('logs',name).read_text().splitlines():
                    s=line.split()
                    if s[0]=='H' and int(s[3])<2 and F(s[-2])*20==j:
                        z[int(s[3])]+=int(s[8])*F(s[-1])
            est=z[1]/z[0]+int(n==20)
            ref=F(trace(n,j,1),trace(n,j,0))
            err=abs(est/ref-1)
            print(n,j,float(ref),float(err))
            assert err<F(1,10**10)
if __name__=='__main__': verify()

