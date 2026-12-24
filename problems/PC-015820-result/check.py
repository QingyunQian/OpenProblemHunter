def check(value):
    if not value: raise ArithmeticError("test failed")

from itertools import combinations
from random import Random
gen=Random(565)
def rank(xs):
    piv={}
    for x in xs:
        while x:
            b=x.bit_length()
            if b in piv:x^=piv[b]
            else:
                piv[b]=x
                break
    return len(piv)
for m in (3,5,8,10):
    for attempt in range(500):
        c={x:gen.randrange(2) for x in range(2-m,4*m+1)}
        cols=[sum(c[j-i]<<(j-1) for j in range(1,4*m+1)) for i in range(m)]
        words=[0]
        for col in cols:words+=[a^col for a in words]
        dist=min(v.bit_count() for v in words[1:])
        if 2*dist>m:break
    check(2*dist>m)
    D=[0]*m
    for t in range(1,7*m+1):
        for i in range(m):
            j=t-i
            if 1<=j<=4*m:
                check(t-2*i==2*j-t==j-i)
                D[i]^=c[t-2*i]<<(j-1)
        if t>=5*m:
            check(D==cols)
            r=(t-5*m+1)//2
            for k in range(m+1):
                check(rank([D[i] for i in range(k,m) if t-2*i>5*m])==max(0,r-k))
            # Independently count full images and both intra-side kernels for every cut.
            if m<=5:
                for cut in range(-10*m,10*m+1):
                    P=sum(1<<(j-1) for j in range(1,4*m+1) if 2*j-t<=cut)
                    I=sum(1<<i for i in range(m) if t-2*i<=cut)
                    cross=rank([a & ~P if I>>i&1 else a & P for i,a in enumerate(D)])
                    l=len({(u&I,w&P) for u,w in enumerate(words)})
                    h=len({(u&~I,w&~P) for u,w in enumerate(words)})
                    check(l*h==2**(m+cross))
    print("messages",m,"minimum output distance",dist,"growth window checked")
