# SPDX-License-Identifier: Apache-2.0
"""Uniform redshift comparison in the radiation example, using Arb balls."""
from flint import arb as A,ctx
from fractions import Fraction as Q
ctx.prec=192

def hull(a,b):
    return A(a).union(A(b))
def harmonic(n):
    return sum((1/A(i) for i in range(1,n+1)),A(0))
def radius(e):
    return A(0,e)
def pos(x):return x>0
def neg(x):return x<0

def root(fun,l,h,down,steps=46):
    assert (neg if down else pos)(fun(h))
    assert (pos if down else neg)(fun(l))
    for _ in range(steps):
        m=(l+h)/2
        s=fun(m)
        if (pos if down else neg)(s):l=m
        elif (neg if down else pos)(s):h=m
        else:raise ArithmeticError(str(m))
    return hull(l,h)

def dipole():
    # G_1^2/z^2, using the absolutely convergent series below z=1
    c=[4/A((i+1)*(i+2)*(2*i+1)*(2*i-1)*(2*i-2)) for i in range(2,97)]
    def F(z):return sum((1+z)**(-j) for j in range(1,5))
    def minus(z):return sum(j*(1+z)**(-j-1) for j in range(1,5))
    def difference(z):
        H=A(7)/18-2*z.log()/9-sum(a*z**(2*k-2) for k,a in enumerate(c,2))
        return 4*(H+radius(z**192/96**4))-F(z)**2
    assert 4*(A(7)/18+2*A(100).log()/9)<F(A(3)/100)**2
    slope=8/A(9)+4*(sum((2*k-2)*a for k,a in enumerate(c,2))+8/A(3*96**3))
    assert slope<A('1.1')
    for i in range(256):
        z=(3+97*A(i)/256)/100
        h=(3+97*A(i+1)/256)/100
        assert 2*z*F(h)*minus(h)>slope
    lo=root(difference,1/A(10)**9,1/A(100),True,66)
    hi=root(difference,A(3)/100,A(1),False)
    poly=[Q(1,3),-Q(4,45),Q(1,180)] # (1/3 - y/30)(1 - y/6)
    lb=sum(2*p*q*Q(4**(1+j+k),1+j+k) for j,p in enumerate(poly) for k,q in enumerate(poly))
    assert lb>Q(1,4)
    print('dipole brackets',lo.str(14),hi.str(14),'lower bound from z=1',lb)

cut=400
err=A(10000)*(A(121)/150)**cut/(1-A(121)/150)
assert err<1/A(10)**29
rad=radius(err)
def data(X,alpha,dalpha=None):
    # Prepare coefficients of 1 + q^2 sum_t q^(2t) (a_t + b_t log q).
    g=[]
    P,J,Px,Jx,H=A(1),A(0),A(0),A(0),A(0)
    for t in range(cut):
        if t:
            H+=1/A(t)
            a,b=(1-X*t*(t-1))/t**2,(2*t-1)*X/(2*t**2)
            da,db=-A(t-1)/t,A(2*t-1)/(2*t**2)
            P,J,Px,Jx=a*P,a*J+b*P,a*Px+da*P,a*Jx+da*J+b*Px+db*P
        n=2*t+4
        c=8*A((-1)**t)/(n*(n-1)*(n-2)*(n-3))
        base=alpha-H-sum(1/A(n-j) for j in range(4))
        p,b=c*(P*base-J),c*P
        g.append((p,b,(2*t+2)*p+b,(2*t+2)*b,
                  c*(Px*base+P*(dalpha if dalpha is not None else A(0))-Jx),c*Px))
    return g

def val(q,g,m=0):
    u=v=A(0)
    q2=q*q
    for row in reversed(g):
        u=u*q2+row[m]
        v=v*q2+row[m+1]
    return (q if m==2 else q2)*(u+v*q.log())+(1 if m==0 else 0)+rad
def disc(q,X,h,g,m=0):
    a=1+h*q
    F=1-X**2*q**4/a**4
    y=4*val(q,g,m)
    if m==0:return y-F*F
    if m==2:return y+8*F*X**2*q**3/a**5
    return y+4*F*X*q**4/a**5
def intervals(n,l,h):
    for i in range(n):yield hull(l+(h-l)*i/n,l+(h-l)*(i+1)/n)
def single(L):
    X=1/A(L*(L+1)) if L else A(0)
    h=X.sqrt()
    alpha=harmonic(L)+X.log()/2 if L else A.const_euler()
    g=data(X,alpha)
    return X,h,g

def decreasing(X,h,g,label):
    a=A(1)/8
    b=A(11)/5
    # Endpoints and every interval in the partition are checked.
    assert disc(a,X,h,g)>0
    assert disc(b,X,h,g)<0
    cells=0
    stack=[(a,b)]
    while stack:
        l,r=stack.pop()
        if disc(hull(l,r),X,h,g,2)<0:
            cells+=1
            continue
        if r-l<1/A(10)**5:raise ArithmeticError((label,l,r,disc(hull(l,r),X,h,g,2)))
        mid=(l+r)/2
        stack.extend([(l,mid),(mid,r)])
    return cells

def high():
    assert A.const_euler()>A('.577') and A.const_euler()+1/A(6*72)<A('.581')
    # All ell >= 8 with X=1/[ell(ell+1)] including X=0.
    # h=sqrt(X) can be enclosed independently, as it occurs only in smooth denominators.
    alpha=hull('.577','.581')
    slope=hull('.164','.167')
    h=hull('0','.12')
    total=0
    for X in intervals(4,A(0),1/A(72)):
        g=data(X,alpha,slope)
        total+=decreasing(X,h,g,'uniform')
        for q in intervals(8,A('1.54'),A('1.56')):
            assert disc(q,X,h,g,4)>0
    print('all ell >= 8 and limiting profile, decreasing cells',total)

def run():
    print('Interval certificate for 4 G^2 - F^2')
    dipole()
    high()
    old=A(3)
    for L in (2,3,4,5,6,7,8,10,20,100,0):
        X,h,g=single(L)
        n=decreasing(X,h,g,L) if 0<L<8 else '-'
        v=root(lambda q:disc(q,X,h,g),1/A(8),11/A(5),True)
        assert v<old
        old=v
        if L>=8 or L==0:assert A('1.54')<v and v<A('1.56')
        if L:print('ell',L,'cells',n,'q',v.str(14),'z',(1/(v*h)).str(14))
        else:print('limit q',v.str(14),'z/sqrt(ell(ell+1))',(1/v).str(14))
    print('All sign, derivative and ordering tests passed')

if __name__=='__main__':run()
