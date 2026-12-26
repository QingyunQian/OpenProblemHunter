# SPDX-License-Identifier: Apache-2.0
"""Exact identities for the rotating STU solution (g=1). No floating point."""
import sympy as sp
def reduce_fraction(expr):
    return sp.cancel(sp.together(expr))

def zero(label,*arr):
    for z in arr:
        r=reduce_fraction(z)
        if r!=0: raise AssertionError((label,r))
    print(label,'OK',len(arr))

def frame():
    # The common factors of 2m cancel here. A, B are squared rotations.
    # c^2=1+z, A_i=1+A z, B_i=1+B z. The remaining radical products are
    # treated as indeterminates whenever their coefficients vanish separately.
    A,B=sp.symbols('A B')
    X,Y=1-A,1-B
    p=X*Y
    z=sp.symbols('u:3')
    ca,sb,cb,sa,ab,cs,w=sp.symbols('ca sb cb sa ab cs w')
    # ca = a C Ahat, sb = b S Bhat, cb = b C Bhat, sa = a S Ahat,
    # ab = a b Ahat Bhat, cs = C S, w = a b C S Ahat Bhat.
    m1=m2=m3=m4=m5=m6=j=k=qa=0
    for i,h,l in ((0,1,2),(1,2,0),(2,0,1)):
        v=z[i]
        D=(v-z[h])*(v-z[l])
        C,U,V=1+v,1+A*v,1+B*v
        R=z[h]*z[l]
        F=(1+z[h])*(1+z[l])
        G=(1+A*z[h])*(1+A*z[l])
        H=(1+B*z[h])*(1+B*z[l])
        m1+=(v*C*G*H+A*B*U*V*F*R-2*w)/D
        qa+=v*(v*C*G*H+A*B*U*V*F*R-2*w)/D
        m2+=(A*v*U*F*H+B*C*V*R*G-2*w)/D
        m3+=(B*v*V*F*G+A*C*U*R*H-2*w)/D
        tu=-ca*(v*H+B*V*R)+sb*(C*G+A*U*F)
        tv=-cb*(v*G+A*U*R)+sa*(C*H+B*V*F)
        uv=ab*(v*F+C*R)-cs*(A*U*H+B*V*G)
        m4+=tu/D
        m5+=tv/D
        m6+=uv/D
        j+=v*tu/D
        k+=v*tv/D
    zero('Wu frame',m1-p,m2-(B-A)*X,m3-(A-B)*Y,m4,m5,m6)
    zero('angular momenta',j+ca-sb*X**2,k+cb-sa*Y**2)
    S1=sum(z)
    S2=sum(z[i]*z[i-1] for i in range(3))
    S3=sp.prod(z)
    E=sp.prod(1+t for t in z)*(1/X+1/Y-1)+sp.S.Half-(1+p)*S2/2-(1+(A+B)*p)*S3
    zero('energy',2*(E-(1/X+1/Y)*qa)+1+2*S1+(A+B+A*B)*S2+4*A*B*S3)
    # Sign calibration at b=0 by the ratios given in the text.
    mat=sp.Matrix([[1,-(1+A*v)/(1+v),1/v] for v in z])
    VDM=sp.prod(z[j]-z[i] for i in range(3) for j in range(i+1,3))
    zero('orientation',mat.det()*sp.prod(v*(1+v) for v in z)-VDM*X)

frame()
A,B,x,y,a,r,s1,s2,s3,q=sp.symbols('A B x y a r E F G q')
s=x+y
W=(A-y)*(y-B)
H=W*(1-y)
p=(1-A)*(1-B)
v=1+y-A-B
e=1+a
c=e/a
d=s+r+y/a
P=s**3+s1*s**2+s2*s+s3
t1=1+a*(r-s1)
t0=(p-(1+a*r)**2+s2*a*a)/(2*a)
def t(u):return t0+t1*u+a*u*u
def vanishes(z):return reduce_fraction(z)==0
def dx(z):return sp.diff(z,x)
def dy(z):return sp.diff(z,y)
lm=-d*v-W/a-t(-s)
ln=-W*(s+r+1/a)
D=reduce_fraction(d**2*(v+2*a*(v-t1)-a*a*(s1-s))+2*e*d*lm+e**2*P-c**2*H)
zero('radial and scalar curvature',dy(D),dx(dx(D))+dy(dy(H))-2*(3*s+s1))
U=-lm/d-e*P/d**2
Z=-ln/d
A0=dx(U)+c*dx(Z)/d
A1=(U+dy(Z))/d
cross=reduce_fraction(dy(U)+c*A1+D/H*dx(Z)/d)
zero('mixed self-dual coefficient',cross)
def Q(z):
    return s**2+(s1-z)*s+s2-s1*z+z*z
def T(z):
    return t1+a*(z-s)+e*Q(z)/d
alpha=dx(T(q))
beta=(T(q)-1+y)/d
assert vanishes(dy(T(q))-1+c*beta)
assert vanishes(alpha+beta-(2*s+s1-q)/d)
def total(z):
    pol=sp.Poly(reduce_fraction(z),q)
    return sum(ck*w for ck,w in zip([pol.nth(i) for i in range(4)],[3,s1,s1**2-2*s2,s1**3-3*s1*s2+3*s3]))
def exterior(X,Y):
    return (dx(X),dx(Y),dy(X),X+dy(Y))
zero('diagonal self-dual coefficient',(2*d*(A0-A1)+total((s+q)*(alpha-beta))))
zero('Ricci form',*exterior(-3*v+total(T(q))-(dx(D)-c*dy(H))/d,-3*W-dy(H)))

D1=dx(D).subs(x,0)
R=(D1-A-B-A*B-s2-2*s1)/2
zero('mass shortening',R-(t0+(2*r+(A+B)/a-s1)*(1+a*r)))

# Magnetic potential and angular block cancellations
ell_m=lambda z:v*(z-r-y/a)-W/a-t(z)
ell_n=lambda z:W*(z-r-1/a)
zero('magnetic potentials',
    ell_m(q)+d*U+(s+q)*(T(q)-v)-(e/d)*((s+q)*Q(q)-P),
    ell_n(q)+d*Z-(s+q)*W)
zero('angular cross',d*W*(1+a)+e*ln+c*H)

zero('Ricci potential and thermal identity',
     -3*v+total(T(q))-(dx(D)-c*dy(H))/d+2-A-B,
     -3*W-dy(H)+A+B-2*A*B-(2-A-B)*y,
     dy(U*d+c*Z)-D/(a*d**2))


# LNO (32) times d^4. Expand the two other roots only after clearing denominators.
Tsum=-dx(lm)*d**3-(e*dx(P)+c*dx(ln)+dy(ln))*d**2+(e*P+2*c*ln)*d
zero('ASD coefficient',d**4*(A0+A1)-Tsum)
j,k=sp.symbols('j k')
def theta(u,v):
    return -2*a*d**2+(2*e-1)*(u+v)*d-2*e*u*v
w=s+q
mx=4*((d*dx(D)-2*D)*(d-w)+(d*dy(H)-2*c*H)*(d-c*w))
mx+=4*Tsum+2*(w*w+dx(P))*d**2
ids={s1:q+j+k,s2:q*j+j*k+k*q,s3:q*j*k}
zero('Maxwell projection',sp.expand(mx.subs(ids)-2*theta(w,s+j)*theta(w,s+k)))

import runpy
runpy.run_path('rank.py',run_name='__main__')
runpy.run_path('sample.py')
