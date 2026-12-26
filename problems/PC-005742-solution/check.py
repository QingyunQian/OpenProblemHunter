# SPDX-License-Identifier: Apache-2.0
"""Direct checks in Cartesian fields, independent of tree-level phase elimination."""
import sympy as S
from itertools import product

t,w,x,s=S.symbols("mu w x s", real=True)
# Fixed-density single-singlet contact at a=c=2,b=1,mu=1.
Q=x+2-1/(x+2)
G=-1/((x+2)**4*Q**2*(Q+4+x*Q.diff(x))**2)
assert G.subs(x,0)<0
for k in range(1,9):
    num,den=S.fraction(S.cancel(G.diff(x)/Q**k))
    coeff=[]
    for i in range(k):
        coeff.append((num.coeff(x,i)-sum(den.coeff(x,i-j)*coeff[j] for j in range(i)))/den.coeff(x,0))
    assert (-1)**k*coeff[-1]<0
print("contact n=2,...,10: opposite signs")

d,e=S.Rational(2,3),-S.Rational(1,3)
v=10
D=S.Rational(1,20)
h,p,r,q=S.symbols("h p r q",real=True)
rho=v*(1+d*t*t)+h
rr=v*e*t*t+r
A2=rho**2+p**2
u=(A2-v*v)/(2*v)
H=(2-s)/((2-s)**2-1)
R=-1/((2-s)**2-1)

def check(charged):
    Y=(rho*rr+p*q)/v if charged else rr
    Z=(rho*q-p*rr)/v
    V=u**2+u*Y+Y**2
    if charged:
        V+=D*Z**2/2+(rr**2+q**2)**2/100
    U=V-t*t*(A2+(rr**2+q**2 if charged else 0))/2
    fields=[h,p,r,q] if charged else [h,p,r]
    size=len(fields)
    inds=range(size)
    zeros=dict.fromkeys(fields,0)
    def trunc(f):
        g=S.expand(f)
        return sum(t**i*g.coeff(t,i) for i in range(3))
    def vertex(indices):
        return trunc(U.diff(*[fields[i] for i in indices]).subs(zeros))
    mass=S.Matrix(size,size,lambda i,j:vertex((i,j)))
    J=S.zeros(size)
    J[0,1]=1
    if charged:
        J[2,3]=1
    J=J-J.T
    cub={k:vertex(k) for k in product(inds,repeat=3)}
    qua={k:vertex(k) for k in product(inds,repeat=4)}
    def tree(W):
        S0=4*W**2
        ext=[S.Matrix([-2*S.I*t*W*a*d,1,-2*S.I*t*W*a*e]+
                      ([e*t*t*(1+S0/D)] if charged else [])) for a in [1,1,-1,-1]]
        def source(i,j):
            return S.Matrix([trunc(sum(cub[l,m,n]*ext[i][m]*ext[j][n]
                        for m,n in product(inds,repeat=2))) for l in inds])
        amp=-trunc(sum(val*S.prod(ext[i][idx] for i,idx in enumerate(key))
                       for key,val in qua.items()))
        for j,k,l,z0,z2,E in [(1,2,3,S0,0,2*W),(2,1,3,0,0,0),(3,1,2,-S0,-4*d*S0,0)]:
            P=mass-(z0+t*t*z2)*S.eye(size)+2*S.I*t*E*J
            if j==2: # static forward pole decouples, use the radial subspace
                mask=S.diag(*([1,0,1]+([0] if charged else [])))
                P=mask*P*mask+S.eye(size)-mask
            P0=P.subs(t,0)
            G=P0.inv()
            Q=P-P0
            F=G-G*Q*G+G*Q*G*Q*G
            amp+=trunc((source(k,l).T*F*source(0,j))[0])
        factor=1-t*t*(8*d+2*S0*H.diff(s).subs(s,0))
        return trunc(amp*factor).coeff(t,2)
    target=-4*d*s**3*H.diff(s).subs(s,-s)-2*s**3*H.diff(s).subs(s,0)*(H+H.subs(s,-s))-4*s**2*(H+d)**2
    if charged:
        target+=4*s**3*((R+e)**2/(D-s)+e*(R+R.subs(s,-s))/D)
    odd=(target-target.subs(s,-s))/2
    for W in (S.Rational(1,12),S.Rational(1,16)):
        measured=(tree(W)-tree(S.I*W))*v**2/2
        expected=odd.subs(s,4*W**2)
        print("charged",charged,"s",4*W**2,"difference",S.simplify(measured-expected))
        assert S.simplify(measured-expected)==0
    low=odd.series(s,0,10).removeO().expand()
    print("v^2 times odd mu^2 coefficients", [low.coeff(s,k) for k in (3,5,7,9)])
    assert all(low.coeff(s,k)*(1 if charged else -1)>0 for k in (3,5,7,9))

check(False)
check(True)
