"""Read integer B tuples from cpp/graph.cpp. Exact integer arithmetic only."""
import sys, json
from pathlib import Path

def multiply(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out

def bell(n):
    out=set()
    for i in range(n//2+1):
        for j in range(n//2+1-i):
            v=[1]
            for k in range(i): v=multiply(v,[1,0,2])
            for k in range(j): v=multiply(v,[1,0,-2])
            for k in range(n-2*i-2*j): v=multiply(v,[1,1])
            out.add(tuple(v))
    return out

def check(n,stream):
    # q=a*/sqrt(2) is the unique positive root of 3q^3-2q^2-2q-1.
    S=1<<80
    def f(x):return 3*x**3-2*x*x*S-2*x*S*S-S**3
    L,H=S,2*S
    while H-L>1:
        c=(L+H)//2
        if f(c)<0:L=c
        else:H=c
    assert f(L)<0<f(H)
    # Each component of (q*(1+i))^r times S lies in [lower,upper].
    X=[];Y=[];a,b=1,0
    for i in range(n+1):
        for T,w in ((X,a),(Y,b)):
            u,v=sorted((w*L**i*S,w*H**i*S))
            T.append((u//S**i,-((-v)//S**i)))
        a,b=a-b,a+b
    low=(S*S+2*L*S+2*L*L)**n
    factor=S**(2*n-2)
    special=bell(n)
    # At the cubic root (1+2q+2q^2)^2=1+16q^4.
    p=multiply([1,2,2],[1,2,2])
    p[0]-=1;p[4]-=16
    assert p==multiply([-1,-2,-2,3],[0,-4])
    source=None
    if n<=6:
        d=json.loads((Path(__file__).parent/'data/certificates_data.json').read_text())
        source=set(map(tuple,d['n%d_orbits'%n]))
    old=None;count=0;worst=0;arg=None
    def mag(T,v):
        lo=hi=0
        for w,(x,y) in zip(v,T):
            if w>=0:lo+=w*x;hi+=w*y
            else:lo+=w*y;hi+=w*x
        return max(abs(lo),abs(hi))
    for line in stream:
        v=tuple(map(int,line.split()))
        assert len(v)==n+1 and v[0]==1 and sum(map(abs,v))<=2**n
        label=sum(x<<(10*i) for i,x in enumerate(v[1:]))
        assert old is None or label>old
        old=label;count+=1
        if source is not None:source.remove(v)
        if v in special:
            special.remove(v);continue
        high=(mag(X,v)**2+mag(Y,v)**2)*factor
        if high>worst:worst=high;arg=v
    assert not special and not source
    assert count=={5:441,6:2766,7:26129,8:386571}[n]
    print(n,count,len(bell(n)),(worst*10**9+low-1)//low,arg)
    assert worst<low
if __name__=='__main__':
    if not __debug__:raise SystemExit("enable assertions")
    check(int(sys.argv[1]),sys.stdin)
