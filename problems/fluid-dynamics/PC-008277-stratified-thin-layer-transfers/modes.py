"""Independent Fourier convolution tests. Coefficients are rational.
A velocity cosine has equal real coefficients at opposite wavevectors.
We store imaginary coefficients of its nonlinear acceleration divided by i.
"""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
def dot(p,q): return sum(x*y for x,y in zip(p,q))
def add(p,q): return tuple(x+y for x,y in zip(p,q))
def mul(c,p): return tuple(c*x for x in p)
def neg(p):return mul(-1,p)
def tor(p):return (-p[1],p[0],0)
def projected_z(k,f):
    return f[2]-F(k[2]*dot(k,f),dot(k,k))
def wave(k,f):
    h=k[0]**2+k[1]**2
    if not h:return (0,0,0)
    z=projected_z(k,f)
    return (-F(k[0]*k[2]*z,h),-F(k[1]*k[2]*z,h),z)
def term(p,u,q,v):
    return wave(add(p,q),mul(-dot(u,q),v))
n=0
for a,b,c,d,r in product(range(-3,4),range(-3,4),range(-3,4),range(-3,4),[-3,-1,1,3]):
    if not (a or b) or not (c or d):continue
    p=(a,b,0)
    q=(c,d,r)
    k=add(p,q)
    v=term(p,tor(p),q,tor(q))
    assert v==term(q,tor(q),p,tor(p))
    assert dot(k,v)==0 and dot(tor(k),v)==0
    # Real perpendicular amplitudes, with no i in either velocity.
    assert v[2]==-F(r*(a*d-b*c)**2,dot(k,k))
    assert term((0,0,r),(3,4,0),p,tor(p))==(0,0,0)
    n+=1
print("ordered mean/toroidal geometry tests",n)
m=0
for a,b,c in product([1,2,4,7],[1,3,5],[1,2,6,12]):
    p=(a,0,0)
    q=(0,b,c)
    A,B,N=F(2,3),F(-5,7),F(7,2)
    velocity={p:(0,A/2,0),neg(p):(0,A/2,0),q:(B/2,0,0),neg(q):(B/2,0,0)}
    z=defaultdict(F)
    for i,u in velocity.items():
        for j,v in velocity.items():
            if i==neg(j):continue
            k=add(i,j)
            z[k]+=projected_z(k,mul(-dot(u,j),v))
    support={k for k,v in z.items() if v}
    assert len(support)==4
    assert all(k[0]**2+k[1]**2==a*a+b*b and abs(k[2])==c for k in support)
    conv=N*N*sum(v*v for v in z.values())/2
    assert conv==N*N*(A*B*a*b*c)**2/(2*(a*a+b*b+c*c)**2)
    # Separately check a nonzero scalar shell exchange by the mean.
    k=add(p,q)
    # b(q)=cos part, b(k)=sin part divided by i, amplitude 1 each.
    transfer=defaultdict(F)
    for i in (p,neg(p)):
        for j in (q,neg(q)):
            out=add(i,j)
            if out==k or out==neg(k):
                w=F(-1,2) if out==k else F(1,2)
                transfer[1]+=w*(-dot(velocity[i],j))/2
        for j in (k,neg(k)):
            out=add(i,j)
            if out==q or out==neg(q):
                w=F(-1,2) if j==k else F(1,2)
                transfer[0]+=dot(velocity[i],j)*w/2
    assert transfer[1]==A*b/4==-transfer[0]
    m+=1
print("two-cosine conversion and potential shell tests",m)
print("all identities checked over rationals")
