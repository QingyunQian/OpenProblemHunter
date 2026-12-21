"""Independent integer audit via inverse radial transform. Run with Python 3.10+."""
from math import comb as C,lcm
from fractions import Fraction as F
from functools import lru_cache
from itertools import accumulate,combinations,product

@lru_cache(5000)
def K(M,a,e):
    # Coefficients in (1+z)^(M-a) (1-z)^a
    z=[1]
    for i in range(e):
        v=(M-2*a)*z[-1] - ((M+1-i)*z[-2] if i else 0)
        b,r=divmod(v,i+1)
        assert r==0
        z.append(b)
    return z

def invert(M,D):
    p=K(M,D,M)
    e=next(i for i,b in enumerate(p) if b<=0)-1
    L=lcm(*(C(M,j) for j in range(e+1)))
    h=[L*p[j]//C(M,j) for j in range(e+1)]
    # Compute H and F pointwise, with no boundary-convolution shortcut.
    vals=[]
    for i in range(M+1):
        a=sum(x*y for x,y in zip(h,K(M,i,e)))
        vals.append(2*(D-i)*a*a)
    B=[]
    for j in range(min(60,M)+1):
        v=sum(x*y for x,y in zip(vals,K(M,j,M)))
        a,r=divmod(v,2**M)
        assert r==0 and a>=0
        B.append(a)
    return vals[0],B

@lru_cache(5000)
def odd(q,j):
    return [(C(q,j)-K(q,c,j)[j])//2 for c in range(q+1)]

def enough(m,k,d,B,top):
    if 2**k*B[0]>top:
        return True
    q=m-k
    W=min(6*q,5*q+3*((d-2)//2)+1)
    total=B[0]
    for j in range(1,min(q,(len(B)-1)//6)+1):
        p=C(q,j)
        v=odd(q,j)
        l=W//m
        b=max(0,v[l+1]-v[l]) if l<q else 0
        U=min(C(q-1,j-1)*W,max(b*W + m*(val-b*c) for c,val in enumerate(v)))
        z=U//p
        slope=max([0]+[(B[z]-B[i])//(i-z) for i in range(z+1,6*j+1)])
        total+=max(0,min(p*B[i]+slope*(p*i-U) for i in range(1,6*j+1)))
        if total*2**k>top:
            return True
    return False

def audit(N,G,old):
    cnt=0; difficult=0
    for d in range(7,N+1):
        t=d//2-1
        for m in range(d,N+1):
            k=m-d+1
            def good(x):
                n0=2*(m+t)-x
                return n0<=N and x*d*d>G*n0
            if not good(k):
                continue
            while k>1 and good(k-1):
                k-=1
            cnt+=1
            ball=accumulate(C(m,w) for w in range(m//2+1))
            if any(V*(m*d-2*w*(m-w))*2**k > m*d*2**m for w,V in enumerate(ball)):
                continue
            top,B=invert(m+(d&1),d+(d&1))
            assert enough(m,k,d,B,top),(m,k,d)
            difficult+=1
    print(N,cnt,difficult,G,'reduction',round(100*(1-G/old),3),'percent',flush=True)

def toy():
    # All ordered triples of distinct nonempty supports on 4 points
    # where every support except the last meets a later support.
    checked=0
    for a,b,c in product(range(1,16),repeat=3):
        if not (b&c and a&(b|c)) or len({a,b,c})<3:
            continue
        S=a|b|c
        for x in range(16):
            if x&~S:
                continue
            y=x
            for r,later in [(a,b|c),(b,c),(c,0)]:
                T=r&~later
                if 2*(y&T).bit_count()>T.bit_count():
                    y^=r
            assert y.bit_count()<=sum(t.bit_count()//2 for t in (a&~(b|c),b&~c,c))
            checked+=1
    print('Ordered small cluster checks',checked,flush=True)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    toy()
    for t in [(144,F(968,9),F(845,6)),(288,F(51984,143),F(4232,9)),
              (512,F(8381,8),F(21853,16))]:
        audit(*t)
