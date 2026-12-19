"""PC-5015. Exact integer tests except for the labelled Bessel diagnostic."""
from fractions import Fraction
from math import comb,gcd
from mpmath import mp as mp

def O8(J):
    # t=q^(1/2). Keep even powers of the eight NS fermions.
    # Prefix 1 corresponds to physical level -1/2.
    v=[1]+[0]*(2*J)
    for n in range(1,2*J+1):
        if n%2:
            for _ in range(8):
                for i in range(2*J,n-1,-1):v[i]+=v[i-n]
        else:
            for _ in range(8):
                for i in range(n,2*J+1):v[i]+=v[i-n]
    return v[::2]

def mass_only():
    a=O8(100)
    assert a[:4]==[1,36,402,3064],a[:4]
    print('O8 dressed',a[:6])
    for j,k in [(7,11),(27,41),(71,90)]:
        u,v=a[j],a[k]
        # rows (u^2,u),(v^2,v). Find weights giving row (1,1).
        L=Fraction(1-v,u*(u-v)); R=Fraction(1-u,v*(v-u))
        assert L*u**2+R*v**2==1 and L*u+R*v==1
        closed=[L*(u*u+s*u)/2+R*(v*v+s*v)/2 for s in [-1,1]]
        assert closed==[0,1]
        op=[]
        for n in [0,1,2]:
            high=2*n*(n+32)*u
            op.append(Fraction(high,u))
        assert op==[0,66,136]
        print('heavy indices',j,k,'closed (-,+)',*closed,'open n=0,1,2',*op)

def geom(v,k,sign):
    v=v.copy()
    for j in range(k,len(v)):v[j]+=sign*v[j-k]
    return v

def trace(residual,sign):
    v=residual.copy()
    for n in range(1,len(v)):v=geom(v,n,sign)
    return v

def recover(D,T,cut,j):
    # Caller supplies integer-indexed tails only, plus the lowest possible index.
    assert j*j+0>=cut and 2*j-1>cut-1
    x=j*j
    out=[]
    for r in range(cut):
        m=x+r
        y=T[m]-D[m]-2*sum((-1)**k*D[m-k*k] for k in range(1,j))
        assert y%2==0
        out.append((-1)**j*(y//2))
    return out

def parity():
    tests=0
    for b in range(1,18):
        # Sparse, nonsigned seed and dense signed seed. Zero shift may be polar,
        # massless or positive depending on the physical origin of the tower.
        for seed in [[1,0,0,4],[0,2,0,0,0,7],[(-1)**i*(i**3+1) for i in range(34)]]:
            v=seed+[0]*(450-len(seed))
            D=trace(v,1);T=trace(v,-1)
            for j in [b+1,b+2,b+3]:
                ot=dict(enumerate(D[b:],b));tt=dict(enumerate(T[b:],b))
                assert recover(ot,tt,b,j)==D[:b]
                tests+=1
    print('two-trace heavy-only tests',tests,'PASS')

def ford():
    # 1/Delta, weight -12, one polar coefficient at -1.
    # Numerics, not a rigorous interval evaluation of transcendental functions.
    mp.dps=65
    K=48
    roots={k:[mp.exp(-2j*mp.pi*s/k) for s in range(k)] for k in range(1,K+1)}
    for x,expected in [(-4,0),(-2,0),(-1,1),(0,24),(1,324),(2,3200),(3,25650)]:
        acc=mp.mpc(0)
        for k in range(1,K+1):
            # a h == -1 modulo k. Beta=-1 so phase is -(x h + a)/k.
            kl=sum(roots[k][(x*h-pow(h,-1,k))%k] for h in range(k) if gcd(h,k)==1)
            acc+=kl*mp.hyp0f1(14,4*mp.pi**2*x/k**2)/mp.mpf(k)**14
        scale=(2*mp.pi)**14/mp.factorial(13)
        err=abs(acc*scale-expected)
        bound=scale*mp.exp(4*mp.pi**2*abs(x)/(14*K**2))/(12*mp.mpf(K)**12)
        print('Ford x',x,'expected',expected,'abs error',mp.nstr(err,6),'tail <=',mp.nstr(bound,6))
        assert err<bound
    print('PASS')
if __name__=='__main__':
    mass_only();parity();ford()
