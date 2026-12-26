"""Physical shared-pulse check and a separate binary label calculation."""
import cmath
from math import pi, cos, sin
from itertools import product, combinations

def require(x):
    if not x:
        raise ArithmeticError("failed check")

def chi(mask, val):
    return (-1)**bin(mask & val).count("1")

def labels(n,edges,t):
    def L(v):
        y=[0]*n
        for i,j in edges:
            y[i]^=v[i]^v[j]
            y[j]^=v[i]^v[j]
        return y
    d=[0]*n
    for i,j in edges:
        d[i]^=1
        d[j]^=1
    out=d[:]
    p=[0]*n
    w=L(d)
    for j in range(1,t):
        out=[a+(b<<j) for a,b in zip(out,w)]
        p,w=w,[a^b for a,b in zip(p,L(w))]
    return out

# Lists are in time order, i.e. rightmost operator first.
def inv(g):
    return [(gate,-ang) for gate,ang in g[::-1]]
def masks(u,v,t):
    def Z(r):
        word=[]
        pos=0
        F=[("C",pi/2),("B",pi/4)]
        for j in range(1-t,t):
            if (r>>abs(j))&1:
                step=pos-j
                word+=(F if step>=0 else inv(F))*abs(step)+[("C",pi)]
                pos=j
        return word+(F if pos>=0 else inv(F))*abs(pos)
    x=Z(u)+[("B",-pi/4)]+Z(u)+[("B",pi/4)]
    z=Z(v)
    return x,z

def test(n,edges,t):
    labs=labels(n,edges,t)
    N=2**n
    spins=[[1-2*((i>>k)&1) for k in range(n)] for i in range(N)]
    cost=[sum(s[i]==s[j] for i,j in edges) for s in spins]
    pairs=list(combinations(range(n),2))
    def apply(word,a):
        for gate,ang in word:
            if gate=="C":
                a=[w*cmath.exp(-1j*ang*c) for w,c in zip(a,cost)]
            else:
                c,b=cos(ang),-1j*sin(ang)
                for j in range(n):
                    a=[c*z+b*a[i^(1<<j)] for i,z in enumerate(a)]
        return a
    plus=[N**(-.5)]*N
    measured={}
    for u,v in product(range(1<<t),repeat=2):
        x,z=masks(u,v,t)
        def kernel(sign):
            post=z+[("B",sign*pi/16)]+z+[("B",pi/16)]
            # Tangents for signed cost, ordinary cost.
            a=apply(x,plus)
            b=apply(inv(x)+post,a)
            ds=apply(inv(x)+post,[-1j*c*w for w,c in zip(a,cost)])
            dt=apply(x+inv(x)+post,[-1j*c*w for w,c in zip(plus,cost)])
            def slopes(der):
                dp=[2*(p.conjugate()*q).real for p,q in zip(b,der)]
                return [sum(val*s[i]*s[j] for val,s in zip(dp,spins)) for i,j in pairs]
            return 2*sum(a*b for a,b in zip(slopes(ds),slopes(dt)))
        got=kernel(1)-kernel(-1)
        exp=sum(chi(u^v,labs[i])*chi(u,labs[j])+chi(u^v,labs[j])*chi(u,labs[i]) for i,j in edges)
        require(abs(got-exp)<1e-8)
        measured[u^v,u]=round(got)
    for i,j in product(range(1<<t),repeat=2):
        recovered=sum(val*chi(r,i)*chi(s,j) for (r,s),val in measured.items())
        expected=sum(int(labs[a]==i and labs[b]==j)+int(labs[b]==i and labs[a]==j) for a,b in edges)
        require(recovered==expected*4**t)
    print("vertices",n,"edges",len(edges),"labels",labs,"mask pairs",4**t,"passed")

if __name__=="__main__":
    test(5,[(0,1),(1,2),(2,3),(3,4),(1,3)],3)
    test(7,[(0,3),(0,4),(0,5),(1,2),(1,5),(1,6),(2,4),(2,5),(3,4),(5,6)],4)
    test(6,[(i,(i+1)%6) for i in range(6)],3)

def depth_two(n,edges):
    # Evaluate tr(W(x) W(y)) from the two mixed mixer tangents.
    from math import acos
    spins=[[1-2*((i>>k)&1) for k in range(n)] for i in range(2**n)]
    costs=[sum(s[i]==s[j] for i,j in edges) for s in spins]
    deg=[sum(i in e for e in edges) for i in range(n)]
    def tangent(x):
        t=acos(x)
        a=[cmath.exp(-1j*t*c) for c in costs]
        dp=[2*(z.conjugate()*(-1j)*sum(a[i^(1<<k)] for k in range(n))).real/(2**n)
            for i,z in enumerate(a)]
        return [sum(v*s[i]*s[j] for s,v in zip(spins,dp))/(2*sin(t))
                for i,j in combinations(range(n),2)]
    for x,y in product([-.91,-.5,.15,.8],repeat=2):
        val=sum(a*b for a,b in zip(tangent(x),tangent(y)))
        expect=sum((x**(deg[i]-1)+x**(deg[j]-1))*(y**(deg[i]-1)+y**(deg[j]-1))
                   for i,j in edges)
        require(abs(val-expect)<1e-9)
    print("two-angle degree polynomial passed, degrees",deg)

if __name__=="__main__":
    depth_two(6,[(0,1),(0,2),(1,2),(2,3),(2,4),(3,4)])
    depth_two(7,[(i,(i+1)%7) for i in range(7)])
