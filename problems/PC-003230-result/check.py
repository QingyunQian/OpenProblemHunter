def check(value):
    if not value: raise ArithmeticError("test failed")

from math import exp, expm1, gamma, sqrt, pi, cos, sin, isclose

def simpson(f,a,b,n=1600):
    h=(b-a)/n
    return h*(f(a)+f(b)+sum((4 if i%2 else 2)*f(a+h*i) for i in range(1,n)))/3

for R in (1.5,2,5):
    for Q in (.04,.5,3,18):
        F=-expm1(-Q)+expm1(-R*Q)/R
        val=simpson(lambda v:v*(1-1/R)*exp(-v*Q),0,1)+simpson(lambda v:(1-v/R)*exp(-v*Q),1,R)
        check(isclose(val*Q**2,F,abs_tol=4e-8))
        angles=[2*pi*i/128 for i in range(128)]
        coeff=sum(cos(4*a)*(exp(-Q)+4*(sin(a)*cos(a))**2*F) for a in angles)/64
        check(abs(coeff+F/2)<1e-12)
    C=15*(1-1/R)/(16*pi)
    def profile(x):
        a=x*x/(4*R)
        b=x*x/4
        f=lambda y:y**2.5*exp(-y)/gamma(3.5)
        return simpson(lambda y:f(y)*(y/b-1/R)/(1-1/R),a,b)+simpson(f,b,65,8000)
    vals=[]
    for x in (1.,2.,4.,6.,9.):
        def heat(v):
            if v==0: return 0.
            W=min(v,1)-v/R
            return W*(4*pi*v)**(-1.5)*exp(-x*x/(4*v))*x**7/(32*v**4*C)
        a=simpson(heat,0,1,6000)+simpson(heat,1,R,6000)
        check(abs(a-profile(x))<1e-8)
        vals.append(a)
    check(all(v>w for v,w in zip(vals,vals[1:])))
    print("R",R,"heat and gamma agree, contrast",*(round(a,7) for a in vals))
