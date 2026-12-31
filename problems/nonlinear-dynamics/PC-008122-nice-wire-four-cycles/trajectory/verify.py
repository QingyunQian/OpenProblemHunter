"""Exact checks of the four consecutive arc charts and twist recurrence."""
from fractions import Fraction as F

def add(*ps):
    ans={}
    for p in ps:
        for k,v in p.items(): ans[k]=ans.get(k,0)+v
    return {k:v for k,v in ans.items() if v}

def mul(p,q):
    return add(*[{(i+k,j+m):v*w} for (i,j),v in p.items()
                for (k,m),w in q.items()])

def const(x): return {(0,0):F(x)}
def scale(x,p): return mul(const(x),p)
def sq(p): return mul(p,p)

s,t={(1,0):1},{(0,1):1}
for q,p in [(7,10),(41,58),(239,338),(1393,1970)]:
    R,C=F(1,q),F(p,q)
    assert C*C==2+2*R*R
    l=1/C
    a=l**3
    u=-l*a
    def x(y): return add(const(1),scale(u,sq(y)))
    def v2(y):
        return add(const(R**2),scale(l*l-1-2*u,sq(y)),scale(-u*u-a*a/2,sq(sq(y))))
    d2=add(sq(add(x(s),t)),sq(add(s,scale(-1,x(t)))),
           scale(a*a/2,sq(add(sq(s),sq(t)))),v2(s),v2(t))
    L=add(const(C),scale(l,t),scale(-l,s),scale(a,mul(s,t)))
    assert d2==sq(L)
    assert C-2*l*R-a*R*R>0
    vpp=(l*l-1-2*u)/R
    assert -2*R<=vpp<0 and 1+vpp*R-(u*u+a*a/2)*R*R>0
    print("q",q,"identity OK, 2u, z''^2, v'':",*(round(float(h),8) for h in (2*u,2*a*a,vpp)))
    for i in range(-4,5):
        for j in range(-4,5):
            x0,y0=R*i/5,R*j/5
            x1,y1=x0,y0
            for k in range(4):
                h=-x1
                assert l+a*x1+(-l+a*h)==0
                x1,y1=y1,h
            assert (x1,y1)==(x0,y0)
for b in (F(0),F(1)):
    for c in (F(0),F(1)):
        assert (1-b/2)*(1-c/2)+b*c/4>=F(1,4)
print("Four-step recurrence and limiting cone endpoint products OK")
