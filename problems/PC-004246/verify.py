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
        pre,post=x,inv(x)+z+[("B",pi/8)]+z
        a=apply(pre,plus)
        b=apply(post,a)
        # Exact derivative rule for the inserted cost, computed numerically.
        der=apply(post,[-1j*c*w for w,c in zip(a,cost)])
        dp=[2*(p.conjugate()*q).real for p,q in zip(b,der)]
        got=4*sum(d*c for d,c in zip(dp,cost))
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
