from math import exp,log
s,u=.1,.7
def rho(a):return .70*exp(-3*s*(a-1-u*log(a)))
def p(a):return (-1+s*(a-u))*rho(a)
def b(a):return .25/a**3+rho(a)+p(a)
for a in (.4,.6,.7,.9,1.):
    dh=1e-5
    deriv=lambda f:(f(a*exp(dh))-f(a*exp(-dh)))/(2*dh)
    if abs(deriv(b)+3*b(a)-deriv(p))>1e-7:raise ArithmeticError
    if a==u and abs(deriv(p)-s*u*rho(u))>1e-8:raise ArithmeticError
    print(a,round(-deriv(p)/b(a),8))

def bracket(a):return 4*a-3*u-3*s*(a-u)**2
if not bracket(.527)<0<bracket(.528):raise ArithmeticError
for j in range(61):
    a=.4+.01*j
    exact=s*rho(a)*bracket(a)
    diff=(p(a*exp(1e-5))-p(a*exp(-1e-5)))/2e-5
    if abs(exact-diff)>2e-9 or (j>=20 and exact<=0):raise ArithmeticError
print("one source sign crossing between .527 and .528, 61 samples checked")
