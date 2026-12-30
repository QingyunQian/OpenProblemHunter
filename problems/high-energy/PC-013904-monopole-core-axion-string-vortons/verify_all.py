"""Restricted to the corrected linear wall model. Historical suites are superseded."""
import sympy as s
x,y,m,t,w=s.symbols('x y m t w', real=True)
# gamma_tt = 1-X^2, gamma_ttheta/R = -XY, gamma_thetatheta/R^2 = -[(1+u)^2+Y^2]
u,X,Y,z=s.symbols('u X Y z',real=True)
# z is an expansion parameter
g=(1+z*u)**2+z**2*Y**2
speed=(s.sqrt(g-z**2*X**2*(1+z*u)**2)+z**2*X*Y)/g
assert s.simplify(s.series(speed,z,0,3).removeO()-(1-z*u+z**2*(u**2-(X**2+Y**2)/2+X*Y)))==0
P=(2+t)*x**3+(4+3*t)*m*x**2+(2+3*t)*(m**2-1)*x+t*m*(m**2-1)
M=s.Matrix([[(2+t)*x*x+2*(1+t)*m*x+t*m*m-2-3*t,2*(1+t)],[-m,x+m]])
assert s.expand(M.det()-P)==0
assert s.expand(P.subs(x,y-m)-((2+t)*y**3-2*m*y**2-(2+3*t)*y+2*m*(1+t)))==0
D=s.factor(s.discriminant(P,x))
assert s.expand(D-4*(m*m-1)*(16*m*m*(1+t)-(3*t+2)**3*(t+2)))==0
assert s.factor(P.subs(m,1))==s.factor(x*x*((2+t)*x+4+3*t))
print('discriminant',D)
for l in [2,3,6,60]:
    q=s.Poly(D.subs(m,l),t)
    assert q.count_roots(0,s.oo)==1
    ints=q.intervals(inf=0,eps=s.Rational(1,10**11))
    print(l,'positive threshold',ints)
for l in range(2,61):
    assert D.subs({m:l,t:100})<0
print('eta=100 m=2..60 all unstable')
for l in [2,5,9]:
    for t0 in [s.Rational(1,10),1,100]:
        p=P.subs({t:t0,m:l})
        roots=s.nroots(p,n=28)
        print('m eta',l,t0,'roots',*[complex(r) for r in roots])
        if t0==s.Rational(1,10):
            g=s.Rational(1,10**7)
            rr=s.nroots(p+s.I*g*x*(x+l),n=28)
            for r in roots:
                near=min(rr,key=lambda a:abs(complex(a-r)))
                d=-r*(r+l)/s.diff(p,x).subs(x,r)
                assert abs(s.im(near)/g-d)<1.e-9
print("PASS")
