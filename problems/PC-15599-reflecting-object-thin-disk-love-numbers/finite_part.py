import sympy as s
x=s.Symbol('x',positive=True)
u=s.Symbol('u',positive=True)
Q=s.Rational
# u=sinh t. Integrate cosh^4(t)-4 cosh^2(t)+6-4 sech^2(t)+sech^4(t)
I=(u*s.sqrt(1+u**2)*(2*u**2+5)/8-2*u*s.sqrt(1+u**2)
   +Q(35,8)*s.asinh(u)-3*u/s.sqrt(1+u**2)-u**3/(3*(1+u**2)**Q(3,2)))
f=u**8/(1+u**2)**Q(5,2)
assert s.simplify(I.diff(u)-f)==0 and I.subs(u,0)==0
B=Q(9,32)*(-Q(19,3)*I+Q(4,3)*u*f)
F=s.series(B.subs(s.asinh(u),s.log(u+s.sqrt(1+u**2))).subs(u,1/x),x,0,1).removeO().expand()
L=-F.coeff(s.log(x))
C=s.expand(F-L*(s.log(2)-s.log(x))).coeff(x,0)
a=s.series(B.diff(u).subs(u,1/x),x,0,2).removeO().expand().coeff(x,1)
assert a==L==-Q(1995,256)
assert C==Q(9071,1024) and C+a/5==Q(7475,1024)
print('log, projected, growing correction, full',L,C,a/5,C+a/5)
