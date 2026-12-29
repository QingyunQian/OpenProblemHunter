import sympy as s
u,t,p,g,a,k,L=s.symbols('u t p g a k L',positive=True)
def inv(A,x):
    H=s.diff(s.log(A),x)
    acc=s.diff(H,x)+H**2
    return tuple(map(s.factor,[H,6*(acc+H**2),12*(acc**2+H**4)]))
Q=inv(t**(-p),t)
for actual,expected in zip(Q,[-p/t,6*p*(1+2*p)/t**2,12*(p**2*(p+1)**2+p**4)/t**4]):
    assert s.simplify(actual-expected)==0
print('power law H,R,K',Q)
X=1+u**2
beta=(u**2-1)/X
H,R,K=inv(X**g/s.sqrt(beta),u)
H0,R0,K0=inv(X**g,u)
print('emergent H',H,'turning u^2',1+1/g)
assert s.simplify(H.subs(u,s.sqrt(1+1/g)))==0
assert s.limit((u-1)**2*R,u,1,dir='+')==6
assert s.limit((u-1)**4*K,u,1,dir='+')==s.Rational(15,2)
print('Lorentzian limits (u-1)^2 R = 6, (u-1)^4 K = 15/2')
for w in [s.Rational(-2,3),0,s.Rational(1,3),1]:
    G=1/(3*(1+w))
    print('w, density fraction at minimum, canonical K at u=1',
          w,s.factor(1/(2+1/G)),K0.subs({u:1,g:G}))
assert s.simplify(s.diff(s.sin(L*k)**2/L**2,k,2)/2-s.cos(2*L*k))==0
print('half second derivative of sin^2(L*k)/L^2 = cos(2*L*k)')
for j in [0,1,2]:
    print('u',1+s.Rational(1,10**(j+1)),'scalar (u-1)^4 K',
          s.N(((u-1)**4*K).subs({g:s.Rational(1,6),u:1+s.Rational(1,10**(j+1))}),9))
