import sympy as s
a,w,u=s.symbols('a w u')
v=1/u+w
P=-a/u**2
F=((3*v-2)*P**4+2*a*v*((3*v-4)*v+2)*P**3+a**2*v**3*(3*(v-2)*v+4)*P**2
   -16*a**2*v**3*(v-1)**2*P-4*a**2*v**4*(3*v-2)*(v-1)**2)
G=s.cancel(u**7*F)
assert G.is_polynomial(a,w,u)
D=a*a-12*a+9
def mod(p):
    return s.rem(s.expand(p),D,a)
def div(p,q):
    return mod(p*s.invert(q,D,a))
g0=G.subs(u,0)
z=s.Rational(1,3)
da=mod(g0.diff(a).subs(w,z))
dw=mod(g0.diff(w,2).subs(w,z))
assert mod(g0.subs(w,z))==mod(g0.diff(w).subs(w,z))==0
print('G0',s.factor(g0),'Ga',da,'Gww',dw)
A=a
W=z
def coeff(H,k):
    poly=s.Poly(H,a,w,u)
    t=0
    for (i,j,r),x in poly.terms():
        if r<=k:
            h=s.Poly(A,u)**i*s.Poly(W,u)**j
            t+=x*h.nth(k-r)
    return mod(t)
for k in range(1,5):
    c=div(-coeff(G,k),da)
    A+=c*u**k
    b=div(-coeff(G.diff(w),k),dw)
    W+=b*u**k
    print(k,'a',c,'w',b)
    assert coeff(G,k)==coeff(G.diff(w),k)==0
assert mod(A.coeff(u,2)-(s.Rational(4,3)-4*a/9))==0
assert mod(A.coeff(u,3)+4*a/27)==0
assert mod(A.coeff(u,4)-(88-8*a)/27)==0
