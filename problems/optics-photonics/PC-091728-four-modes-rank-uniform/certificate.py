from collections import defaultdict, Counter
from itertools import combinations, combinations_with_replacement
from math import factorial, isqrt

def heat():
    a={(0,)*4:1}
    for i,j in list(combinations(range(4),2))*2:
        b=defaultdict(int)
        for m,v in a.items():
            for l,s in [(i,1),(j,-1)]:
                t=list(m); t[l]+=1
                b[tuple(t)]+=v*s
        a=b
    out=[]
    for j in range(7):
        out.append(a)
        b=defaultdict(int)
        for m,v in a.items():
            for i,e in enumerate(m):
                if e>=2:
                    t=list(m);t[i]-=2
                    b[tuple(t)]-=e*(e-1)*v
        a={m:v//(2*j+2) for m,v in b.items()}
        assert all(v%(2*j+2)==0 for v in b.values())
    assert out[-1][(0,)*4]==288
    return out[::-1]

def rows(Q):
    pol=heat()
    assert sum(abs(v) for a in pol for v in a.values())<=2**30
    sums=defaultdict(lambda:[0]*7)
    b=isqrt(2*Q)
    for i,j,h in combinations_with_replacement(range(-b,b+1),3):
        m=(i,j,h,-i-j-h)
        if m[3]<h:continue
        q=sum(t*t for t in m)//2
        if q>Q:continue
        s=sum(max(t,0) for t in m)
        mult=24
        for v in Counter(m).values():mult//=factorial(v)
        for l,d in enumerate(pol):
            sums[q,s][l]+=mult*sum(v*i**a*j**c*h**e*m[3]**f for (a,c,e,f),v in d.items())
    return sums

from math import comb
Q=1200
S=isqrt(2*Q)
N=100
R=1<<600
data=rows(Q)
f=factorial(N)
W=[[comb(N-i,j-i) if i<=j else 0 for i in range(N+1)] for j in range(N+1)]
def cell(p,b):
    # x=(p-u)/b on 0<=u<=1
    assert 16<=p and 4*(p-1)>=b and p<=3*b
    L=300
    A=sum((-p)**j*b**(L-j)*(factorial(L)//factorial(j)) for j in range(L+1))
    d=b**L*factorial(L)
    assert R*3**(L+1)<factorial(L+1)
    z=(R*A)//d
    assert 0<z<R
    fixed=f*b**(N+6)*R
    e=[R]
    for q in range(Q):e.append(e[-1]*z//R)
    C=[[0]*(N+1) for s in range(S+1)]
    # Truncate the exponential, keeping terms of total degree <= N.
    coeff=[[(-1)**j*comb(t,j)*p**(t-j)*b**(6-t) if j<=t else 0 for t in range(7)] for j in range(7)]
    byq=defaultdict(list)
    for (q,s),poly in data.items():
        if not e[q]:continue
        a=[sum(x*y for x,y in zip(row,poly))*e[q] for row in coeff]
        byq[q].append((s,a))
    for q,items in byq.items():
        r=f*b**N
        for j in range(N+1):
            t=r
            for s,a in items:
                C[s][j]+=t*a[0]
            for h in range(1,min(6,N-j)+1):
                for s,a in items:
                    C[s][j+h]+=t*a[h]
            if j<N:
                assert (r*q)%(b*(j+1))==0
                r=r*q//(b*(j+1))
    margin=fixed//10**67
    def test(P,k):
        # Positivity in the Bernstein basis. Short circuit with a power bound.
        if P[0]+sum(min(0,t) for t in P[1:])>margin:return
        for j in range(N+1):
            h=sum(x*y for x,y in zip(W[j][:j+1],P))
            assert h>margin*comb(N,j),(p,b,k,j,h/fixed/comb(N,j))
    test([-sum(s*C[s][j] for s in range(S+1)) for j in range(N+1)],-1)
    for i in range(3):
        for s in range(1,S+1):
            C[s]=[x+y for x,y in zip(C[s-1],C[s])]
    for k,P in enumerate(C):test(P,k)

for b in (8,16,32,64):
    for p in range(min(32,3*b),16,-1):cell(p,b)
    print("b",b,"passed",flush=True)
print("certified",S,len(data))
